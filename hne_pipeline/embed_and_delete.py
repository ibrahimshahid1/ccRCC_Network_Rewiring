"""Fetch, embed and delete each slide, so the study needs only a small fast spool disk.

Stage 03 needs a slide on disk only while it is being embedded. Every later stage reads the
bags, so a slide can go once its bag is written. Slides stay available from GDC by file id.

For each slide without a bag: copy it from --existing if a finished copy there passes its md5,
otherwise download it from GDC. Embed it, then delete the spool copy. --existing is only read.

    python hne_pipeline/embed_and_delete.py F:\\spool --existing E:\\ccrcc_data\\wsi

Safe to stop and rerun: slides with a bag are skipped and partial downloads resume.
A slide that fails to embed stays on the spool, and the next run tries it again.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import os
import queue
import shutil
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402
from contracts import file_sha256, validate_bag
from ledger import Ledger
from download_gdc_slides import (CHUNK, GIB, Run, fetch_slide, is_done, keep_awake,  # noqa: E402
                                 load_manifest, paths)

_spec = importlib.util.spec_from_file_location("stage03", HERE / "03_extract_embeddings.py")
stage03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(stage03)

MIN_FREE_BYTES = 10 * GIB
MAX_FAILURES_IN_A_ROW = 5


class Spool:
    """Limits how many bytes of slides sit on the spool disk at once."""

    def __init__(self, folder, budget):
        self.folder, self.budget = folder, budget
        self.used = 0
        self.changed = threading.Condition()

    def reserve(self, size, stop):
        """Wait for room for one slide. Returns False if the run stopped first."""
        with self.changed:
            while not stop.is_set() and (self.used + size > self.budget
                                         or shutil.disk_usage(self.folder).free < MIN_FREE_BYTES):
                self.changed.wait(5)
            if stop.is_set():
                return False
            self.used += size
            return True

    def release(self, size):
        with self.changed:
            self.used -= size
            self.changed.notify_all()


def copy_verified(row, existing, spool_folder, run):
    """Copy a finished slide from `existing` if its bytes still match the GDC md5."""
    final, partial = paths(spool_folder, row)
    hasher = hashlib.md5()
    try:
        if not is_done(existing, row):
            return False
        os.makedirs(os.path.dirname(final), exist_ok=True)
        with open(paths(existing, row)[0], "rb") as source, open(partial, "wb") as out:
            for block in iter(lambda: source.read(CHUNK), b""):
                out.write(block)
                hasher.update(block)
    except OSError as exc:
        run.log("COPY FAILED, will download %s: %s" % (row[1], exc))
        return False
    if hasher.hexdigest() != row[2]:
        os.remove(partial)
        run.log("BAD COPY on the existing drive, will download %s" % row[1])
        return False
    os.replace(partial, final)
    run.log("COPIED %s (%.2f GiB)" % (row[1], row[3] / GIB))
    return True


def fetcher(tasks, ready, existing, spool_folder, spool, run, failed):
    """Fill the spool from one queue of slides."""
    while not run.stop.is_set():
        try:
            row = tasks.get_nowait()
        except queue.Empty:
            return
        if not spool.reserve(row[3], run.stop):
            return
        run.ledger.set(row[0], "downloading")
        if (existing and copy_verified(row, existing, spool_folder, run)) \
                or fetch_slide(row, spool_folder, run):
            ready.put(row)
        else:
            run.ledger.set(row[0], "failed", "download/copy failed")
            spool.release(row[3])
            if not run.stop.is_set():
                failed.append(row[1])


def remove_slide(spool_folder, row):
    final = paths(spool_folder, row)[0]
    os.remove(final)
    try:
        os.rmdir(os.path.dirname(final))
    except OSError:
        pass


def main():
    parser = argparse.ArgumentParser(description="Fetch, embed and delete TCGA-KIRC slides.")
    parser.add_argument("spool", help="folder on a fast disk; slides stay here only until embedded")
    parser.add_argument("--existing", help="folder with finished slides to copy from, read only")
    parser.add_argument("--streams", type=int, default=3, help="parallel GDC downloads (default 3)")
    parser.add_argument("--spool-gib", type=float, default=40, help="most GiB of slides at once")
    parser.add_argument("--limit", type=int, help="only the first N slides in the order")
    parser.add_argument("--batch", type=int, default=64)
    parser.add_argument("--readers", type=int, default=4, help="tile-reading threads")
    parser.add_argument("--ledger", type=Path)
    parser.add_argument("--require-cuda", action="store_true")
    args = parser.parse_args()

    spool_folder = os.path.abspath(args.spool)
    os.makedirs(spool_folder, exist_ok=True)
    C.SLIDES_DIR = Path(spool_folder)
    run = Run(spool_folder)
    keep_awake()

    manifest = pd.read_csv(C.MANIFEST_CSV)
    if manifest.patient.duplicated().any():
        raise ValueError("This version requires exactly one frozen selected slide per patient")
    records = {r.file_id: r for r in manifest.itertuples()}
    rows = load_manifest(C.FROZEN_MANIFEST)
    if set(records) != {r[0] for r in rows}:
        raise ValueError("Analysis and download manifests select different slide UUIDs")
    rows.sort(key=lambda r: records[r[0]].seq)
    if args.limit:
        rows = rows[:args.limit]
    if args.streams < 1 or args.spool_gib*GIB < max(r[3] for r in rows):
        raise ValueError("Spool budget must fit the largest requested slide, and streams must be positive")
    run.ledger = Ledger(args.ledger or C.DATA / "ledgers" / (file_sha256(C.MANIFEST_CSV)[:16] + ".sqlite"),
                        file_sha256(C.MANIFEST_CSV))
    run.ledger.register(manifest)
    existing = args.existing if args.existing and os.path.isdir(args.existing) else None
    if args.existing and not existing:
        run.log("Existing folder not found, downloading everything: %s" % args.existing)

    spool = Spool(spool_folder, args.spool_gib * GIB)
    ready, from_drive, from_gdc = queue.Queue(), queue.Queue(), queue.Queue()
    todo = 0
    for row in rows:
        has_bag = (C.EMB_DIR / f"{records[row[0]].patient}.h5").exists()
        on_spool = is_done(spool_folder, row)
        if has_bag:
            bag_path = C.EMB_DIR / f"{records[row[0]].patient}.h5"
            validate_bag(bag_path, records[row[0]], C.EMBED_DIM[C.ENCODER])
            run.ledger.set(row[0], "bag_committed", detail="validated existing bag; legacy provenance retained",
                           bag_sha256=file_sha256(bag_path))
            if on_spool:
                remove_slide(spool_folder, row)
            continue
        todo += 1
        if on_spool:
            spool.used += row[3]
            ready.put(row)
        elif existing and is_done(existing, row):
            from_drive.put(row)
        else:
            from_gdc.put(row)
    run.log("Slides: %d requested, %d left: %d on the spool, %d on the existing drive, %d from GDC"
            % (len(rows), todo, ready.qsize(), from_drive.qsize(), from_gdc.qsize()))
    if not todo:
        run.log("ALL DONE: all requested bags validated; no inference or download needed")
        return 0
    if C.EMB_DIR.is_symlink() or C.TILES_DIR.is_symlink():
        raise ValueError("New extraction requires fresh output directories, not imported snapshots")

    device = C.best_device()
    if args.require_cuda and not str(device).startswith("cuda"):
        raise ValueError("CUDA required but unavailable")
    print(f"[start] device {device}, encoder {C.ENCODER_MODEL[C.ENCODER]}, spool {spool_folder}, "
          f"bags in {C.EMB_DIR}", flush=True)
    encoder = stage03.load_encoder(device)
    embed_args = SimpleNamespace(batch=args.batch, readers=args.readers, ledger=run.ledger)

    failed = []
    threads = [threading.Thread(target=fetcher, daemon=True,
                                args=(from_drive, ready, existing, spool_folder, spool, run, failed))]
    threads += [threading.Thread(target=fetcher, daemon=True,
                                 args=(from_gdc, ready, None, spool_folder, spool, run, failed))
                for _ in range(args.streams)]
    for t in threads:
        t.start()

    started = time.time()
    bags, failures_in_a_row = 0, 0
    try:
        while any(t.is_alive() for t in threads) or not ready.empty():
            try:
                row = ready.get(timeout=2)
            except queue.Empty:
                continue
            record = records[row[0]]
            try:
                stage03.process(record, encoder, device, embed_args)
                bag_path = C.EMB_DIR / f"{record.patient}.h5"
                validate_bag(bag_path, record, C.EMBED_DIM[C.ENCODER])
                if not run.ledger.committed(row[0], file_sha256(bag_path)):
                    raise ValueError("Bag is not durably committed; refusing source-slide deletion")
                remove_slide(spool_folder, row)
                bags += 1
                failures_in_a_row = 0
                if bags % 10 == 0:
                    per_hour = bags / (time.time() - started) * 3600
                    left = todo - bags
                    run.log("PROGRESS %d of %d bags this run, %.0f per hour, about %.1f h left"
                            % (bags, todo, per_hour, left / per_hour))
            except Exception as exc:  # one damaged slide must not stop the run
                failures_in_a_row += 1
                failed.append(row[1])
                run.ledger.set(row[0], "failed", str(exc))
                stage03.append_log(f"{record.seq}\t{record.patient}\tFAILED: {exc}\t\t\t\t\t\t\t")
                run.log("EMBED FAILED, slide kept on the spool: %s: %s" % (row[1], exc))
                run.stop.set()
                run.log("STOPPED: failed slide retained; resolve the failure before resuming")
                break
            finally:
                spool.release(row[3])
    except KeyboardInterrupt:
        run.stop.set()
        run.log("Stopped by you. Run the same command again to resume.")
        return 130

    done = sum((C.EMB_DIR / f"{records[r[0]].patient}.h5").exists() for r in rows)
    if done == len(rows):
        run.log("ALL DONE: %d of %d bags exist." % (done, len(rows)))
        return 0
    run.log("FINISHED WITH GAPS: %d of %d bags exist. Failed: %s. Run the same command again."
            % (done, len(rows), ", ".join(failed) or "none listed"))
    return 1


if __name__ == "__main__":
    sys.exit(main())

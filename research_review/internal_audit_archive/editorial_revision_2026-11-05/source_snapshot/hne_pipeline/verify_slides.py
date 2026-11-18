"""Verify every expected SVS by size and MD5; deletion requires --delete-corrupt."""
import argparse
import os
from download_gdc_slides import GIB, hash_existing, keep_awake, load_manifest, paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("--manifest", help="five-column GDC manifest TSV")
    parser.add_argument("--delete-corrupt", action="store_true")
    args = parser.parse_args()
    keep_awake()
    bad, missing, checked = [], [], 0
    for row in load_manifest(args.manifest):
        final = paths(os.path.abspath(args.folder), row)[0]
        if not os.path.isfile(final):
            missing.append(row[1])
            continue
        checked += 1
        if os.path.getsize(final) != row[3] or hash_existing(final).hexdigest() != row[2]:
            bad.append(row[1])
            if args.delete_corrupt:
                os.remove(final)
            print(f"BAD {row[1]}: {'deleted' if args.delete_corrupt else 'retained'}", flush=True)
    print(f"VERIFY DONE: {checked} checked, {len(bad)} corrupt, {len(missing)} missing", flush=True)
    return 1 if bad or missing else 0


if __name__ == "__main__":
    raise SystemExit(main())

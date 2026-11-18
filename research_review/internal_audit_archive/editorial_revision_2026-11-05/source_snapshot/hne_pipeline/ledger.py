"""Durable slide-state ledger for the frozen one-selected-slide cohort."""
from __future__ import annotations
import datetime as dt
import sqlite3
from contextlib import contextmanager
from pathlib import Path

STATES = {"pending", "downloading", "download_verified", "embedded", "bag_committed", "failed"}


class Ledger:
    def __init__(self, path, manifest_sha256):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.connect() as db:
            db.executescript("""
                CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS slides (
                    file_id TEXT PRIMARY KEY, patient TEXT UNIQUE NOT NULL, state TEXT NOT NULL,
                    bag_sha256 TEXT, error TEXT, updated_utc TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS history (
                    file_id TEXT NOT NULL, state TEXT NOT NULL, detail TEXT, updated_utc TEXT NOT NULL);
            """)
            old = db.execute("SELECT value FROM meta WHERE key='manifest_sha256'").fetchone()
            if old and old[0] != manifest_sha256:
                raise ValueError("Ledger belongs to another manifest; use a separate run directory")
            db.execute("INSERT OR IGNORE INTO meta VALUES ('manifest_sha256', ?)", (manifest_sha256,))

    @contextmanager
    def connect(self):
        db = sqlite3.connect(self.path, timeout=30)
        db.execute("PRAGMA journal_mode=WAL")
        db.execute("PRAGMA synchronous=FULL")
        try:
            with db:
                yield db
        finally:
            db.close()

    def register(self, manifest):
        if manifest.patient.duplicated().any():
            raise ValueError("This pipeline version requires one frozen selected slide per patient")
        now = dt.datetime.now(dt.timezone.utc).isoformat()
        with self.connect() as db:
            for row in manifest.itertuples():
                db.execute("INSERT OR IGNORE INTO slides VALUES (?, ?, 'pending', NULL, NULL, ?)",
                           (row.file_id, row.patient, now))

    def set(self, file_id, state, detail=None, bag_sha256=None):
        if state not in STATES:
            raise ValueError(f"Unknown ledger state {state}")
        if state == "bag_committed" and (not bag_sha256 or len(bag_sha256) != 64):
            raise ValueError("A committed bag requires its verified SHA-256")
        now = dt.datetime.now(dt.timezone.utc).isoformat()
        with self.connect() as db:
            changed = db.execute("UPDATE slides SET state=?, bag_sha256=?, error=?, updated_utc=? WHERE file_id=?",
                                 (state, bag_sha256, detail if state == 'failed' else None, now, file_id))
            if changed.rowcount != 1:
                raise ValueError("Unregistered slide")
            db.execute("INSERT INTO history VALUES (?, ?, ?, ?)", (file_id, state, detail, now))

    def committed(self, file_id, sha256):
        with self.connect() as db:
            row = db.execute("SELECT state, bag_sha256 FROM slides WHERE file_id=?", (file_id,)).fetchone()
        return row == ("bag_committed", sha256)

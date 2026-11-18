"""Compatibility entry point for the persistent GDC spool pipeline.

Usage: python hne_pipeline/cloud/embed_streaming.py /persistent/spool [options]
Uses the same frozen Phikon pipeline as local extraction. No cloud resources are created.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from embed_and_delete import main

if __name__ == "__main__":
    raise SystemExit(main())

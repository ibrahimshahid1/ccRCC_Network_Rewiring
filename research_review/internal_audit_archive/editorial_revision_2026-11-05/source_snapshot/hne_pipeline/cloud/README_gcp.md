# Cloud status

The November 2026 continuation runs locally from completed XPS Phikon-v2 embeddings.
No VM, IAM, billing, bucket or cloud-upload operation was performed.

The previous GCS/UNI driver is obsolete. `embed_streaming.py <persistent-spool>` now delegates
to the checksum-verified GDC spool pipeline. See `../README.md` for isolated smoke runs and
fresh output directories. The current implementation freezes one selected slide per patient.

Before any future cloud run, separately verify the VM/container and CUDA environment,
dedicated least-privilege identity, runtime limit, cost alerts, immutable upload prefixes,
remote checksum verification, ledger backups, and shutdown-on-failure behavior. The local
smoke script does not start a VM and therefore does not provide an outer VM shutdown trap.

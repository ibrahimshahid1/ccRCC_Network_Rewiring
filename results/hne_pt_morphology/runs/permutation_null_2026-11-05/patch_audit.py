"""Add the cached-means hash to the scratch copy of the audit. The finished run's audit is not touched."""
import hashlib
import json
import sys

audit_path, cache_path = sys.argv[1:]
audit = json.load(open(audit_path))
audit["mean_embeddings_sha256"] = hashlib.sha256(open(cache_path, "rb").read()).hexdigest()
json.dump(audit, open(audit_path, "w"), indent=2)
print("scratch audit patched", audit["mean_embeddings_sha256"][:12])

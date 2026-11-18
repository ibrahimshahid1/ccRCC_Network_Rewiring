"""Ridge permuted-label nulls on the frozen folds, one process per worker, scratch folder only."""
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
REPO = Path("/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring")
sys.path.insert(0, str(REPO / "hne_pipeline"))
import config as C  # noqa: E402
import train_mil as T  # noqa: E402

R = Path(sys.argv[1])
C.RUNS_DIR = R
cache = R / "input_audit/mean_embeddings.npz"
for arg in sys.argv[2:]:
    seed = None if arg == "none" else int(arg)
    suffix = "" if seed is None else f"_perm{seed}"
    if (R / f"oof_ridge{suffix}.json").exists():
        continue
    T.run("ridge", seed, cache)

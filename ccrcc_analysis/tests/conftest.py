"""Test configuration. CCRCC_TEST_INJECT reintroduces one known bug so that d22_mutation_checks.py can show
that the guarding test fails against it. Normal runs never set this variable."""
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
for path in (ROOT / "ccrcc_analysis", ROOT / "ccrcc_analysis" / "remediation", ROOT / "hne_pipeline", ROOT / "methodology_benchmark"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))


def _inject(name):
    if name == "d01_self_inclusive":
        import sc_reference as SR
        SR.reference_donors = lambda unit, donors, mode: list(donors)
    elif name == "d18_double_argsort":
        import buttner_headtohead as BH
        def old(Xtum, ref):
            rt = Xtum.argsort(1).argsort(1).astype(float)
            rr = ref.argsort().argsort().astype(float)
            a = rt - rt.mean(1, keepdims=True)
            b = rr - rr.mean()
            return (a @ b) / (np.sqrt((a**2).sum(1) * (b**2).sum()) + 1e-12)
        BH.spearman_to_ref = old
    elif name == "cptac_keeps_normals":
        import cptac_io
        original = cptac_io.tumor_rows
        def keep_all(frame):
            names = frame.index.astype(str)
            return frame.loc[~names.isin(["Database_ID", "Patient_ID"])].apply(lambda s: s.astype(float))
        cptac_io.tumor_rows = keep_all
    elif name == "cptac_linear_rna":
        import cptac_io
        original_load = cptac_io.load_omic
        cptac_io.load_omic = lambda filename, genes, root=cptac_io.CPTAC, rna_scale="linear": original_load(filename, genes, root=root, rna_scale="linear")
    elif name == "cv_no_leak_check":
        import cv
        cv.assert_no_leakage = lambda patient_ids, splits, groups=None: True
    elif name == "cv_site_crossing":
        import cv
        original = cv.patient_cv_splits
        def crossing(patient_ids, n_folds=5, n_repeats=5, seed=0, groups=None):
            n = len(patient_ids)
            rng = np.random.default_rng(seed)
            out = []
            for _ in range(n_repeats):
                fold = rng.integers(0, n_folds, n)
                out += [(np.flatnonzero(fold != k), np.flatnonzero(fold == k)) for k in range(n_folds)]
            return out
        cv.patient_cv_splits = crossing
    elif name == "firth_sign_flip":
        import firth_cox as FC
        original = FC._score_info
        def flipped(beta, X, time, event):
            return original(-beta, X, time, event)
        FC._score_info = flipped
    elif name == "ridge_scaler_uses_all":
        import fast_ridge as FR
        class Leaky(FR.Partition):
            def __init__(self, X, train, test):
                mean, sd = X.mean(0), X.std(0)
                sd[sd == 0] = 1.0
                Ztr, Zte = (X[train] - mean) / sd, (X[test] - mean) / sd
                eigval, U = np.linalg.eigh(Ztr @ Ztr.T)
                self.eigval, self.U, self.A, self.train, self.test = np.clip(eigval, 0, None), U, (Zte @ Ztr.T) @ U, train, test
        FR.Partition = Leaky
    elif name == "module_axes_tautology":
        import module_axes as MA
        MA.infiltration_covariate = lambda scores, axis: scores["immune_stromal_infiltration_score"]
    elif name == "amplitude_self_inclusive":
        import module_axes as MA
        def self_inclusive(expr, module_defs, axis):
            import modules as mod
            return __import__("pandas").DataFrame({n: MA.z(mod.module_score(expr, module_defs[n])) for n in MA.AMPLITUDE_AXES}).mean(axis=1)
        MA.leave_out_amplitude = self_inclusive
    elif name == "mixing_on_log_scale":
        import nephron_index as NI
        NI.mix = lambda tumor_values, normal_values, fraction: 2 ** (fraction * np.log2(normal_values + 1) + (1 - fraction) * np.log2(tumor_values + 1)) - 1
    elif name == "consensus_is_gene_median":
        import nephron_index as NI
        NI.f_consensus = lambda tpm, normal, background, segments: NI.f_hat_median(tpm, normal, background)
    elif name == "s2_reml_is_dl":
        import meta_re as MR
        MR.tau2_reml = MR.tau2_dl
    elif name == "s2_hk_wrong_df":
        import meta_re as MR
        original = MR.random_effects
        from scipy import stats as _stats
        def wrong(y, v, method="REML", level=0.95):
            out = original(y, v, method=method, level=level)
            half = _stats.norm.ppf(0.975) * out["se_hk"]
            out["ci_hk"] = (out["mu"] - half, out["mu"] + half)
            return out
        MR.random_effects = wrong
    elif name == "s2_probe_lowest_mean":
        import s2a_third_cohort as S
        original = S.collapse_probes
        def lowest(per_probe, samples):
            means = per_probe[samples].mean(axis=1)
            table = __import__("pandas").DataFrame(dict(probe=per_probe.index, gene=per_probe.gene.to_numpy(), mean_log2=means.to_numpy(), sd_log2=per_probe[samples].std(axis=1).to_numpy()))
            chosen = table.sort_values(["gene", "mean_log2", "probe"], ascending=[True, True, True]).drop_duplicates("gene")
            best = per_probe.loc[chosen.probe, samples].copy()
            best.index = chosen.gene.to_numpy()
            return best.T, per_probe.groupby("gene")[samples].mean().T, table, chosen
        S.collapse_probes = lowest
    elif name == "s2_infiltration_keeps_axis":
        import s2c_module_axes as C
        import modules as mod
        def keeps(zmat, genes, axis_genes):
            parts = [C.z1(zmat[:, [genes[g] for g in gene_set if g in genes]].mean(1)) for gene_set in (mod.IMMUNE, mod.STROMAL)]
            return np.mean(parts, axis=0)
        C.infiltration = keeps
    elif name == "s2_stage_rule_ignores_n":
        import s2a_third_cohort as S
        def ignore_n(tnm):
            text = str(tnm)
            return 0.0 if text[text.index("T") + 1] in "12" and text[text.index("M") + 1] == "0" else 1.0
        S.stage_high_from_tnm = ignore_n
    elif name == "s2_contexts_wrong_scale":
        import s2f_slide_texture as F
        F.TILE_UM = 224.0
    elif name == "s3_fold_residuals_use_all_rows":
        import s3_common as C
        def leaky(Y, pt, train):
            D = C.design(C.rcs_basis(pt, C.rcs_knots(pt)))
            beta, *_ = np.linalg.lstsq(D, Y, rcond=None)
            return Y - D @ beta
        C.fold_residuals = leaky
    elif name == "s3_permute_ignores_blocks":
        import s3_common as C
        C.permute_within = lambda values, blocks, rng: np.asarray(values, float)[rng.permutation(len(values))]
    elif name == "s3_partial_ignores_covariates":
        import s3_common as C
        C.rank_design = lambda *covariates: np.ones((len(covariates[0]), 1))
    elif name == "s3_spline_unrestricted":
        import s3_common as C
        def unrestricted(x, knots):
            x = np.asarray(x, float)
            return np.column_stack([x] + [np.clip(x - t, 0, None) ** 3 for t in np.asarray(knots)[:2]])
        C.rcs_basis = unrestricted
    elif name == "s3_immune_ignores_cptac":
        import s3_common as C
        def no_cptac(tcga_r, tcga_lo, tcga_hi, tcga_q, tcga_beyond, cptac_r, cptac_lo, cptac_hi, cptac_beyond, excess_lo, excess_hi, minimal=0.20):
            if tcga_q < 0.05 and (tcga_lo > 0 or tcga_hi < 0) and abs(tcga_r) >= minimal and tcga_beyond:
                return "SUPPORTED"
            if -minimal < tcga_lo and tcga_hi < minimal:
                return "EXCLUDED"
            if (not tcga_beyond) and -minimal < excess_lo and excess_hi < minimal:
                return "EXCLUDED"
            return "INDETERMINATE"
        C.immune_label = no_cptac
    elif name == "s3_morphology_ignores_random":
        import s3_common as C
        def no_random(validity_ok, t1, t2, t1_pct, t2_pct, t1_q, t2_q, excess_hi):
            if not validity_ok:
                return "INDETERMINATE"
            if t1 > 0 and t2 > 0 and t1_q <= 0.05 and t2_q <= 0.05:
                return "SUPPORTED"
            return "EXCLUDED" if excess_hi < 0.10 else "INDETERMINATE"
        C.morphology_label = no_random
    elif name == "s3_verdict_ignores_gate":
        import s3_common as C
        original = C.verdict
        C.verdict = lambda gate_passes, immune, morphology: original(True, immune, morphology)
    elif name == "s3_swaps_cross_deciles":
        import s3_common as C
        original = C.Pool.__init__
        def merged(self, expr, pool_genes, reference_genes=None):
            original(self, expr, pool_genes, reference_genes)
            everything = np.arange(len(self.genes))
            self.by_decile = {d: everything for d in range(10)}
        C.Pool.__init__ = merged
    elif name == "s3_card_wrong_column":
        import s3_gene_sets as G
        original_card = G.parse_card
        def ids_not_symbols(card_name):
            genes, sources, mapped, header = original_card(card_name)
            return [f"{i}" for i in range(len(genes))], sources, mapped, header
        G.parse_card = ids_not_symbols
    elif name == "s4_i2_tau2_based":
        import meta_re as MR
        MR.i_squared_q = lambda y, v: MR.i_squared(y, v, MR.tau2_reml(y, v))
    elif name == "s4_hk_not_floored":
        import meta_re as MR
        original = MR.random_effects
        def not_floored(y, v, method="REML", level=0.95):
            out = original(y, v, method=method, level=level)
            out["se_hk_trunc"], out["ci_hk_trunc"] = out["se_hk"], out["ci_hk"]
            return out
        MR.random_effects = not_floored
    elif name == "s4_readme_no_code_hash":
        import common
        original = common.write_readme
        common.write_readme = lambda directory, command, seed, inputs, notes="", purpose="", code=None: original(directory, command, seed, inputs, notes=notes, purpose=purpose, code=[])
    elif name == "s4_replay_ignores_values":
        import s4b_replay_immune as R
        original = R.compare_tables
        def blind(original_dir, replay_dir, tables=R.TABLES, tolerance=R.TOLERANCE):
            out = original(original_dir, replay_dir, tables=tables, tolerance=float("inf"))
            out["missing_agree"], out["within_tolerance"] = True, True
            return out
        R.compare_tables = blind
    elif name == "s4_qualified_changes_label":
        import s4e_verdict_qualified as Q
        original = Q.build
        def changed():
            out = original()
            out["rule_labels"]["morphology_limb"] = "INDETERMINATE"
            return out
        Q.build = changed
    elif name == "s4_buffa_rule_ignores_change":
        import s4d_sensitivities as D
        D.read_buffa = lambda table, limit_r=0.99, limit_change=0.01: "immaterial" if bool((table.r_50_51 >= limit_r).all()) else "material"
    elif name == "s5_subset_substring":
        import s5_common as S
        def substring(histologic_type):
            series = __import__("pandas").Series(histologic_type).astype(str)
            return series.index[series.str.contains("clear cell", case=False)]
        S.clear_cell_patients = substring
    elif name == "s5_subset_keeps_flagged":
        import s5_common as S
        S.without = lambda patients, drop: __import__("pandas").Index(list(patients))
    elif name == "s5_list_any_kidney_type":
        import s5_common as S
        S.listed_cases = lambda status: status.index[status != S.NOT_LISTED]
    elif name == "s5_standardizations_swapped":
        import s5_common as S
        rebuilt, all_tumor = S.score_rebuilt, S.score_all_tumor
        S.score_rebuilt, S.score_all_tumor = all_tumor, rebuilt
    elif name == "s5_filter_keeps_pt_panel":
        import s5_common as S
        def keeps_panel(genes, table, pt_panel, keep_types=S.DISTAL_TYPES):
            top = S.highest_type(table, genes)
            return [g for g in genes if top[g] in set(keep_types)]
        S.distal_filter = keeps_panel
    elif name == "s5_filter_keeps_pt_dominant":
        import s5_common as S
        def keeps_all(genes, table, pt_panel, keep_types=S.DISTAL_TYPES):
            top = S.highest_type(table, genes)
            return [g for g in genes if top[g] and g not in set(pt_panel)]
        S.distal_filter = keeps_all
    elif name == "s5_filter_no_cell_threshold":
        import s5_common as S
        original = S.donor_type_means
        S.donor_type_means = lambda matrix, meta, dataset="normal", min_cells=20: original(matrix, meta, dataset, 1)
    elif name == "s5_rule_ignores_status":
        import s5_common as S
        original = S.robustness_read
        def inside_only(estimate, lo, hi, ref_lo, ref_hi, null):
            out = original(estimate, lo, hi, ref_lo, ref_hi, null)
            out["read"] = "robust" if out["inside_reference_interval"] else "sensitive"
            return out
        S.robustness_read = inside_only
    elif name == "s5a_rule_one_cohort":
        import s5_common as S
        S.above_random = lambda r_tcga, q975_tcga, r_cptac, q975_cptac: "above random" if (r_tcga > q975_tcga or r_cptac > q975_cptac) else "not beyond random"
    elif name == "s5_subset_rule_median_anchor":
        import s5_common as S
        S.SUBSET_CORTEX = S.SUBSET_MEDIAN
    elif name:
        raise ValueError(f"Unknown injection: {name}")


_inject(os.environ.get("CCRCC_TEST_INJECT", ""))

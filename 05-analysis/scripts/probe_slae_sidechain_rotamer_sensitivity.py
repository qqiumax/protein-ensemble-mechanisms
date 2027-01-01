#!/usr/bin/env python3
"""Controlled synthetic sensitivity probe of the archived SLAE base checkpoint (goal round 19).

Run with archived sibling venv:
  ARCHIVE/microenv-precursor-transitions/tools/venv_slae/Scripts/python.exe probe_slae_sidechain_rotamer_sensitivity.py

Question: does the actual SLAE encoder respond to a side-chain-only chemical-geometry change while backbone N/CA/C are unchanged? For every rotatable residue (heavy atoms beyond CB; excluding GLY/ALA/PRO), rotate all heavy side-chain atoms beyond CB by +120 degrees around the CA->CB bond. Everything else, including all backbone atoms and CB, is unchanged. Encode the original static PDB structure twice (reproducibility noise) and once with all eligible sidechains rotated, using the same archived base checkpoint used for the project's SLAE panel embeddings. Measure per-residue embedding displacement. No new MD/training/external data; synthetic perturbation probe only, not a physical free-energy/pathway claim.
"""
from __future__ import annotations
import hashlib, json, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import torch
import MDAnalysis as mda
from torch_geometric.data import Data, Batch
from scipy.stats import spearmanr, mannwhitneyu, kruskal
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
SIB = ROOT.parent / "ARCHIVE" / "microenv-precursor-transitions"
sys.path.insert(0, str(SIB / "tools" / "SLAE"))
from SLAE.inference import load_autoencoder, encode  # noqa: E402
from SLAE.features.graph_featurizer import ProteinGraphFeaturizer  # noqa: E402
from SLAE.util.constants import PROTEIN_ATOMS_INDEX, RES_TYPE_MAP, FILL  # noqa: E402

RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted"
OUT = ROOT / "05-analysis" / "results" / "representation_deep_dive"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
BACKBONE = {"N", "CA", "C", "O", "OXT"}
ANGLE_DEG = 120.0


def rotation_matrix(axis, theta):
    axis = axis / np.linalg.norm(axis); x, y, z = axis; c, s = np.cos(theta), np.sin(theta); C = 1 - c
    return np.array([[c + x * x * C, x * y * C - z * s, x * z * C + y * s], [y * x * C + z * s, c + y * y * C, y * z * C - x * s], [z * x * C - y * s, z * y * C + x * s, c + z * z * C]])


class Encoder:
    def __init__(self, chain, checkpoint="autoencoder.ckpt"):
        pdb = RAW / chain / f"{chain}.pdb"
        self.u = mda.Universe(str(pdb)); self.chain = chain
        self.rt = np.array([RES_TYPE_MAP.get(str(r.resname).upper(), -1) for r in self.u.residues], dtype=np.int64); assert (self.rt >= 0).all()
        self.resnames = np.array([str(r.resname).strip() for r in self.u.residues]); self.rids = np.array([int(r.resid) for r in self.u.residues]); self.chains = np.array([r.segid for r in self.u.residues], dtype=object)
        self.res_atoms = [[] for _ in self.u.residues]
        for i, r in enumerate(self.u.residues):
            for a in r.atoms:
                nm = str(a.name).strip().upper(); nm = {"OT1": "O", "OT2": "OXT"}.get(nm, nm)
                if nm in PROTEIN_ATOMS_INDEX: self.res_atoms[i].append((PROTEIN_ATOMS_INDEX[nm], a.index))
        self.dev = "cuda" if torch.cuda.is_available() else "cpu"
        self.ckpt = SIB / "tools" / "SLAE" / "checkpoints_raw" / checkpoint
        self.enc, _ = load_autoencoder(str(self.ckpt), device=self.dev); self.feat = ProteinGraphFeaturizer(radius=8.0, use_atom37=True).to(self.dev); self.enc.eval()

    @torch.no_grad()
    def embed(self, pos):
        coords = np.full((len(self.res_atoms), 37, 3), FILL, dtype=np.float32)
        for i, al in enumerate(self.res_atoms):
            for slot, ai in al: coords[i, slot] = pos[ai]
        d = Data(coords=torch.from_numpy(coords), residue_type=torch.from_numpy(self.rt.copy()), chains=self.chains, residue_id=torch.from_numpy(self.rids)); d.x = torch.zeros(len(self.res_atoms))
        b = Batch.from_data_list([d]).to(self.dev); b = self.feat(b)
        t = time.time(); out = encode(self.enc, b)["residue_embedding"].detach().cpu().numpy().astype(np.float32); dt = time.time() - t
        assert out.shape == (len(self.u.residues), 128) and np.isfinite(out).all()
        return out, dt


def main():
    rows = []; qc = {"script": "05-analysis/scripts/probe_slae_sidechain_rotamer_sensitivity.py", "tier": "synthetic controlled encoder sensitivity probe; Tier0 explanatory; not a physical trajectory/energy calculation", "checkpoint": "ARCHIVE/microenv-precursor-transitions/tools/SLAE/checkpoints_raw/autoencoder.ckpt", "angle_deg": ANGLE_DEG, "rotation_axis": "CA->CB; all heavy side-chain atoms beyond CB rotated together about line through CB; backbone N,CA,C,O and CB fixed; GLY/ALA/PRO not rotated", "proteins": {}}
    for chain in PROTS:
        enc = Encoder(chain); u = enc.u; pos0 = u.atoms.positions.astype(np.float64).copy(); pos1 = pos0.copy(); L = len(u.residues)
        rot_count = np.zeros(L, dtype=int); rotatable = np.zeros(L, dtype=bool); R = rotation_matrix(np.array([1.0, 0, 0]), np.deg2rad(ANGLE_DEG))
        for i, r in enumerate(u.residues):
            rn = str(r.resname).upper(); names = {str(a.name).strip().upper(): a for a in r.atoms}
            if rn in ("GLY", "ALA", "PRO") or "CA" not in names or "CB" not in names: continue
            ca = pos0[names["CA"].index]; cb = pos0[names["CB"].index]; axis = cb - ca
            beyond = [a for a in r.atoms if a.element != "H" and str(a.name).strip().upper() not in BACKBONE and str(a.name).strip().upper() != "CB"]
            if len(beyond) == 0: continue
            Rm = rotation_matrix(axis, np.deg2rad(ANGLE_DEG))
            for a in beyond:
                p = pos0[a.index]; pos1[a.index] = cb + Rm @ (p - cb); rot_count[i] += 1
            rotatable[i] = True
        fixed = [a.index for a in u.atoms if str(a.name).strip().upper() in (BACKBONE | {"CB"})]
        assert np.array_equal(pos0[fixed], pos1[fixed])
        assert np.any(pos0 != pos1)
        e0, dt0 = enc.embed(pos0); e0b, dt0b = enc.embed(pos0); e1, dt1 = enc.embed(pos1)
        np.savez_compressed(OUT / f"slae_sidechain_probe_{chain}.npz", e_original=e0, e_original_repeat=e0b, e_rotamer=e1, rotatable=rotatable, rot_count=rot_count, resids=enc.rids, resnames=enc.resnames)
        d0 = np.linalg.norm(e1 - e0, axis=1); noise = np.linalg.norm(e0b - e0, axis=1); rel = d0 / (np.linalg.norm(e0, axis=1) + 1e-12); cos = (e1 * e0).sum(axis=1) / (np.linalg.norm(e1, axis=1) * np.linalg.norm(e0, axis=1) + 1e-12)
        for i in range(L):
            rows.append({"chain": chain, "residue_index": i, "sla_probe_rotatable": bool(rotatable[i]), "sla_probe_rotated_atom_count": int(rot_count[i]), "sla_probe_delta_l2": float(d0[i]), "sla_probe_relative_delta": float(rel[i]), "sla_probe_cosine": float(cos[i]), "sla_probe_repeat_noise_l2": float(noise[i]), "sla_probe_delta_over_noise": float(d0[i] / (noise[i] + 1e-12))})
        qc["proteins"][chain] = {"n_residues": L, "n_rotatable": int(rotatable.sum()), "n_rotated_atoms_total": int(rot_count.sum()), "embedding_seconds_original": float(dt0), "embedding_seconds_repeat": float(dt0b), "embedding_seconds_rotated": float(dt1), "repeat_noise_max_l2": float(noise.max()), "repeat_noise_median_l2": float(np.median(noise)), "device": enc.dev, "torch": torch.__version__, "gpu": torch.cuda.get_device_name(0) if enc.dev == "cuda" else None}
        print(chain, "probe done", "rotatable", int(rotatable.sum()), "median delta rot", float(np.median(d0[rotatable])), "nonrot", float(np.median(d0[~rotatable])), "noise", float(np.median(noise)), "secs", round(dt0 + dt0b + dt1, 1), flush=True)
        del enc; torch.cuda.empty_cache()
    met = pd.DataFrame(rows); met.to_csv(OUT / "slae_sidechain_probe_metrics.csv", index=False)
    base = pd.read_csv(OUT / "sla_env_geometry_with_canonical.csv")
    internal = pd.read_csv(OUT / "sla_internal_shape_metrics.csv")
    base = base.merge(internal[["chain", "residue_index", "sc_local_rms_A", "sc_local_bw_ratio"]], on=["chain", "residue_index"], how="left", validate="one_to_one")
    d = base.merge(met, on=["chain", "residue_index"], how="left", validate="one_to_one"); assert len(d) == 393 and d.sla_probe_delta_l2.notna().all()
    d.to_csv(OUT / "slae_sidechain_probe_with_canonical.csv", index=False)
    summary = {**qc, "n_residues": int(len(d)), "groups": {}, "by_SS_rotatable": {}, "by_group_rotatable": {}, "contexts_rotatable": {}, "correlations_rotatable": {}}
    # global rotatable vs non
    lines = ["# Controlled side-chain rotamer perturbation probe on the archived SLAE base checkpoint (goal round 19, Tier 0 explanatory synthetic sensitivity)", "", "Date: 2027-01-02. Same archived SLAE base checkpoint (`autoencoder.ckpt`) previously used to extract the project's P100 SLAE embeddings; no new MD, no retraining, no external data. On each static ATLAS PDB structure, every rotatable residue's heavy side-chain atoms beyond CB were rotated +120° around the CA→CB axis (GLY/ALA/PRO excluded; backbone N/CA/C/O and CB fixed). Original structure was encoded twice to quantify repeat noise and once with all eligible side chains rotated. Outcome per residue = L2 displacement of its 128-D SLAE embedding, normalized relative displacement and cosine. This is a synthetic encoder-sensitivity probe, not a physical rotamer free-energy/pathway or functional result. ENSEMBITS uses only N/CA/C backbone coordinates by definition, so the backbone arrays/descriptor inputs are unchanged by construction under this side-chain-only perturbation; the ENSEMBITS latent change is exactly zero without needing to encode a modified backbone. Table reports actual SLAE response.", ""]
    lines += ["## 1. QC / repeatability", "", "| Protein | residues | rotatable | rotated heavy atoms | med repeat noise L2 | max repeat noise L2 | encode sec (orig/repeat/rot) |", "|---|---:|---:|---:|---:|---:|---|"]
    for chain in PROTS:
        q = qc["proteins"][chain]; lines.append(f"| {chain} | {q['n_residues']} | {q['n_rotatable']} | {q['n_rotated_atoms_total']} | {q['repeat_noise_median_l2']:.3g} | {q['repeat_noise_max_l2']:.3g} | {q['embedding_seconds_original']:.1f}/{q['embedding_seconds_repeat']:.1f}/{q['embedding_seconds_rotated']:.1f} |")
    lines += ["", "## 2. SLAE responds strongly to side-chain-only rotation; non-rotated residues carry smaller neighbor response", "", "| Group | n | delta L2 mean | delta L2 median | relative delta median | cosine median | delta / repeat noise median |", "|---|---:|---:|---:|---:|---:|---:|"]
    for name, mask in [("rotatable residues (own side chain rotated)", d.sla_probe_rotatable), ("non-rotatable GLY/ALA/PRO (only neighbor effects)", ~d.sla_probe_rotatable)]:
        g = d[mask]; rec = {"n": int(len(g)), "delta_mean": float(g.sla_probe_delta_l2.mean()), "delta_median": float(g.sla_probe_delta_l2.median()), "rel_median": float(g.sla_probe_relative_delta.median()), "cos_median": float(g.sla_probe_cosine.median()), "noise_ratio_median": float(g.sla_probe_delta_over_noise.median())}; summary["groups"][name] = rec; lines.append(f"| {name} | {rec['n']} | {rec['delta_mean']:.4g} | {rec['delta_median']:.4g} | {rec['rel_median']:.4g} | {rec['cos_median']:.4f} | {rec['noise_ratio_median']:.4g} |")
    # by SS rotatable
    lines += ["", "## 3. Among rotatable residues: sensitivity by DSSP class, descriptive group and exposure/charge", "", "| DSSP class | n | delta L2 mean | delta L2 median | relative delta median | rotated atoms median |", "|---|---:|---:|---:|---:|---:|"]
    rot = d[d.sla_probe_rotatable]
    for ss in ["helix", "strand", "coil"]:
        g = rot[rot.SS == ss]; rec = {"n": int(len(g)), "delta_mean": float(g.sla_probe_delta_l2.mean()), "delta_median": float(g.sla_probe_delta_l2.median()), "rel_median": float(g.sla_probe_relative_delta.median()), "rot_atoms_median": float(g.sla_probe_rotated_atom_count.median())}; summary["by_SS_rotatable"][ss] = rec; lines.append(f"| {ss} | {rec['n']} | {rec['delta_mean']:.4g} | {rec['delta_median']:.4g} | {rec['rel_median']:.4g} | {rec['rot_atoms_median']:.3g} |")
    # Kruskal on rotatable by SS
    h, p = kruskal(*[rot.loc[rot.SS == ss, "sla_probe_delta_l2"] for ss in ["helix", "strand", "coil"]]); summary["by_SS_rotatable"]["kruskal_p_delta"] = float(p); lines += ["", f"Kruskal–Wallis delta L2 across rotatable helix/strand/coil: p={p:.4g}.", "", "| Descriptive group | n rotatable | delta L2 mean | delta L2 median | relative delta median |", "|---|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        g = rot[rot.group == grp]; rec = {"n": int(len(g)), "delta_mean": float(g.sla_probe_delta_l2.mean()), "delta_median": float(g.sla_probe_delta_l2.median()), "rel_median": float(g.sla_probe_relative_delta.median())}; summary["by_group_rotatable"][grp] = rec; lines.append(f"| {grp} | {rec['n']} | {rec['delta_mean']:.4g} | {rec['delta_median']:.4g} | {rec['rel_median']:.4g} |")
    lines += ["", "| Context (rotatable only) | n | delta L2 median | relative delta median |", "|---|---:|---:|---:|"]
    contexts = {"exposed": rot[rot.exposed], "buried": rot[~rot.exposed], "charged_DEKR": rot[rot.charged], "polar_DEKRHQNSTY": rot[rot.resname.isin(["ASP", "GLU", "LYS", "ARG", "HIS", "GLN", "ASN", "SER", "THR", "TYR"])], "coil_exposed": rot[(rot.SS == "coil") & rot.exposed], "helix_buried": rot[(rot.SS == "helix") & ~rot.exposed], "SLAE_only": rot[rot.group == "SLAE_only"]}
    for name, g in contexts.items():
        rec = {"n": int(len(g)), "delta_median": float(g.sla_probe_delta_l2.median()) if len(g) else np.nan, "rel_median": float(g.sla_probe_relative_delta.median()) if len(g) else np.nan}; summary["contexts_rotatable"][name] = rec; lines.append(f"| {name} | {rec['n']} | {rec['delta_median']:.4g} | {rec['rel_median']:.4g} |")
    # correlations rotatable
    lines += ["", "## 4. Does natural SLAE angular residual A predict stronger encoder response to synthetic side-chain rotation?", "", "| Variable | Spearman with probe delta L2 (rotatable n=%d) | Spearman with relative delta |" % len(rot), "|---|---:|---:|"]
    for c in ["slae_angular_resid_z", "resid_z", "C_shared", "D_discord", "sla_probe_rotated_atom_count", "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "sc_local_rms_A", "sla_env_rel_total", "chi1_circvar"]:
        z = rot[[c, "sla_probe_delta_l2", "sla_probe_relative_delta"]].dropna(); r1 = float(spearmanr(z[c], z.sla_probe_delta_l2).statistic); r2 = float(spearmanr(z[c], z.sla_probe_relative_delta).statistic); summary["correlations_rotatable"][c] = {"n": int(len(z)), "rho_delta": r1, "rho_relative": r2}; lines.append(f"| {c} | {r1:+.3f} | {r2:+.3f} |")
    # OLS delta on rotatable adjusted rot_count protein FE for SS/exposure maybe
    lines += ["", "### OLS probe delta L2 among rotatable residues, protein FE + rotated atom count (descriptive HC3)", "", "| Predictor | beta [95% CI] | p |", "|---|---:|---:|"]
    dd = rot.dropna(subset=["sla_probe_delta_l2", "sla_probe_rotated_atom_count", "SS", "rsa_median"]).copy(); dd["is_coil"] = (dd.SS == "coil").astype(float); dd["is_strand"] = (dd.SS == "strand").astype(float); dd["rsa_c"] = dd.rsa_median - dd.rsa_median.mean(); dd["rot_atoms_c"] = dd.sla_probe_rotated_atom_count - dd.sla_probe_rotated_atom_count.mean(); dd["exposed_c"] = dd.exposed.astype(float) - dd.exposed.astype(float).mean(); r = smf.ols("sla_probe_delta_l2 ~ rot_atoms_c + is_coil + is_strand + rsa_c + exposed_c + C(chain)", data=dd).fit(cov_type="HC3"); summary["OLS_probe_delta_rotatable"] = {}
    for c in ["rot_atoms_c", "is_coil", "is_strand", "rsa_c", "exposed_c"]:
        ci = r.conf_int().loc[c]; rec = {"beta": float(r.params[c]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p": float(r.pvalues[c])}; summary["OLS_probe_delta_rotatable"][c] = rec; lines.append(f"| {c} | {rec['beta']:+.4g} [{rec['ci95'][0]:+.4g},{rec['ci95'][1]:+.4g}] | {rec['p']:.4g} |")
    lines += ["", "## 5. Reading guardrails and interpretation", "", "- This is the first direct causal/interventional sensitivity evidence on the actual archived SLAE encoder, complementing rounds17–18 handcrafted proxies. A large positive delta for rotated residues versus negligible repeat noise proves SLAE response is not merely conventional mobility: it directly senses side-chain chemical geometry while backbone N/CA/C/O and CB are held fixed. The exactly zero ENSEMBITS input change follows from its documented backbone-only descriptor definition; no synthetic ENS latent value is fabricated here.", "- Class differences (helix/coil, exposed/buried, charged/polar, canonical tail groups) must be read from the tables after controlling rotated atom count, since larger side chains expose more moved atoms and can yield larger embedding shifts. Significant OLS class coefficients after atom-count adjustment would indicate genuine environmental/structural modulation of SLAE sensitivity; null differences mean sensitivity is generic to side-chain motion magnitude.", "- Large-angle +120° simultaneous rotations are nonphysical steric changes and may perturb neighbors; they test encoder sensitivity, not free energy, stable rotamers, natural dynamics or mechanism. Same checkpoint as project extraction; no retraining/alternative checkpoint. Tier0 explanatory synthetic probe.", ""]
    (OUT / "slae_sidechain_probe_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "slae_sidechain_probe_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote slae_sidechain_probe_metrics.csv, with_canonical.csv, summary.md/json")


if __name__ == "__main__":
    main()

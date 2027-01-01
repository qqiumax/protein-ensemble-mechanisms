#!/usr/bin/env python3
"""Fresh explicit-solvent unbiased E. coli DHFR trajectory on OpenMM CUDA.

This makes genuinely NEW integration trajectories for the frozen DHFR test.
It starts from the protein-only ATLAS 3dau_A coordinates but rebuilds hydrogens,
solvent and velocities independently. A new trajectory is not confirmation by
itself; the frozen analysis still requires multiple independent replicas and
conditions. Output is local and gitignored when large binary.
"""
from __future__ import annotations
import argparse, json, os, sys, time
from pathlib import Path
import openmm
from openmm import LangevinMiddleIntegrator, MonteCarloBarostat, Platform, unit
from openmm.app import (PDBFile, Modeller, ForceField, Simulation, PME, HBonds,
                        DCDReporter, StateDataReporter)

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PDB = ROOT / "04-data/raw/atlas/extracted/3dau_A/3dau_A.pdb"
DT_PS = 0.002


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", default=str(DEFAULT_PDB))
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--padding-nm", type=float, default=0.9)
    ap.add_argument("--ionic-molar", type=float, default=0.15)
    ap.add_argument("--minimize-iter", type=int, default=500)
    ap.add_argument("--equil-ps", type=float, default=20.0)
    ap.add_argument("--production-ps", type=float, default=100.0)
    ap.add_argument("--state-ps", type=float, default=10.0)
    ap.add_argument("--dcd-ps", type=float, default=100.0)
    ap.add_argument("--checkpoint-ps", type=float, default=1000.0,
                    help="Save a progress.chk checkpoint every this many production ps (0 disables periodic checkpoints)")
    ap.add_argument("--platform", default="CUDA")
    ap.add_argument("--precision", default="mixed")
    ap.add_argument("--ff-preset", choices=["amber14", "charmm36"], default="amber14",
                    help="amber14 = amber14-all.xml + amber14/tip3pfb.xml; charmm36 = charmm36.xml + charmm36/water.xml")
    args = ap.parse_args()
    out = Path(args.outdir).resolve(); out.mkdir(parents=True, exist_ok=True)
    done = out / "done.json"
    if done.exists():
        print("already done", done); return
    t0 = time.time()
    pdb = PDBFile(args.pdb)
    modeller = Modeller(pdb.topology, pdb.positions)
    # Input is protein-only but includes hydrogens from the original ATLAS frame.
    # Strip H and non-protein residues; rebuild with the new force field.
    delete = []
    for atom in modeller.topology.atoms():
        res = atom.residue
        is_h = atom.element is not None and atom.element.symbol == "H"
        if is_h or res.name in ("HOH", "WAT", "NA", "CL") or res.name not in {
            "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
            "MET","PHE","PRO","SER","THR","TRP","TYR","VAL","HID","HIE","HIP","CYX"}:
            delete.append(atom)
    log("input atoms", modeller.topology.getNumAtoms(), "deleting", len(delete))
    if delete:
        modeller.delete(delete)
    ff_files = ["amber14-all.xml", "amber14/tip3pfb.xml"] if args.ff_preset == "amber14" else ["charmm36.xml", "charmm36/water.xml"]
    ff = ForceField(*ff_files)
    modeller.addHydrogens(ff, pH=7.0)
    log("protein atoms after H", modeller.topology.getNumAtoms())
    modeller.addSolvent(ff, model="tip3p", padding=args.padding_nm * unit.nanometer,
                        ionicStrength=args.ionic_molar * unit.molar)
    n_atoms = modeller.topology.getNumAtoms()
    n_res = modeller.topology.getNumResidues()
    log("solvated atoms", n_atoms, "residues", n_res)
    system = ff.createSystem(modeller.topology, nonbondedMethod=PME,
                             nonbondedCutoff=1.0 * unit.nanometer,
                             constraints=HBonds, rigidWater=True)
    system.addForce(MonteCarloBarostat(1.0 * unit.bar, args.temperature * unit.kelvin, 25))
    integrator = LangevinMiddleIntegrator(args.temperature * unit.kelvin, 1.0 / unit.picosecond, DT_PS * unit.picoseconds)
    integrator.setRandomNumberSeed(args.seed)
    avail = [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())]
    if args.platform not in avail:
        raise RuntimeError(f"requested platform {args.platform} not in {avail}")
    platform = Platform.getPlatformByName(args.platform)
    props = {"Precision": args.precision} if args.platform in ("CUDA", "OpenCL") else {}
    simulation = Simulation(modeller.topology, system, integrator, platform, props)
    simulation.context.setPositions(modeller.positions)
    log("platform", args.platform, props, "minimizing")
    simulation.minimizeEnergy(maxIterations=args.minimize_iter)
    # Initialize fresh velocities from the requested independent seed.
    simulation.context.setVelocitiesToTemperature(args.temperature * unit.kelvin, args.seed)
    eq_steps = max(1, int(round(args.equil_ps / DT_PS)))
    log("equilibrating steps", eq_steps)
    simulation.step(eq_steps)
    state0 = simulation.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=False)
    PDBFile.writeFile(simulation.topology, state0.getPositions(), open(out / "equilibrated.pdb", "w"), keepIds=True)
    simulation.reporters.append(StateDataReporter(str(out / "state.csv"), max(1, int(round(args.state_ps / DT_PS))),
                                                  step=True, time=True, potentialEnergy=True, kineticEnergy=True,
                                                  temperature=True, density=True, speed=True))
    simulation.reporters.append(DCDReporter(str(out / "production.dcd"), max(1, int(round(args.dcd_ps / DT_PS)))))
    prod_steps = max(1, int(round(args.production_ps / DT_PS)))
    equilibration_wall = time.time() - t0
    log("production steps", prod_steps, "wall_s_so_far", round(equilibration_wall, 1))
    chunk = max(1, min(prod_steps, int(round(100.0 / DT_PS))))  # log every <=100 ps
    done_steps = 0
    production_t0 = time.time()
    next_checkpoint = max(1, int(round(args.checkpoint_ps / DT_PS))) if args.checkpoint_ps > 0 else None
    while done_steps < prod_steps:
        n = min(chunk, prod_steps - done_steps)
        simulation.step(n); done_steps += n
        if next_checkpoint is not None and done_steps >= next_checkpoint and done_steps < prod_steps:
            simulation.saveCheckpoint(str(out / "progress.chk"))
            (out / "progress.json").write_text(json.dumps({"production_steps_done": done_steps, "production_ps_done": done_steps * DT_PS,
                                                           "production_ps_total": args.production_ps, "wall_s": time.time() - t0, "status": "running"}), encoding="utf-8")
            while next_checkpoint <= done_steps:
                next_checkpoint += max(1, int(round(args.checkpoint_ps / DT_PS)))
        log("production", done_steps, "/", prod_steps, "steps; wall", round(time.time() - production_t0, 1))
    simulation.saveCheckpoint(str(out / "final.chk"))
    state = simulation.context.getState(getEnergy=True)
    wall = time.time() - t0; prod_wall = time.time() - production_t0
    rec = {"status": "ok", "openmm": openmm.version.version, "platform": args.platform, "precision": args.precision,
           "input_pdb": str(args.pdb), "seed": args.seed, "temperature_K": args.temperature,
           "padding_nm": args.padding_nm, "ionic_molar": args.ionic_molar, "forcefield_preset": args.ff_preset, "forcefield": ff_files,
           "integrator": "LangevinMiddleIntegrator", "dt_ps": DT_PS, "n_atoms": n_atoms, "n_residues": n_res,
           "equil_ps": args.equil_ps, "production_ps": args.production_ps, "equil_wall_s": equilibration_wall,
           "production_wall_s": prod_wall, "total_wall_s": wall, "ns_per_day_production": args.production_ps / 1000.0 / (prod_wall / 86400.0),
           "potential_energy_kJ_mol": state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)}
    done.write_text(json.dumps(rec, indent=2), encoding="utf-8")
    log(json.dumps(rec))


if __name__ == "__main__":
    main()

"""Functional offline probe for llps-gpu (OpenMM + HPS/CALVADOS/Mpipi + CoDropleT/AF2)."""

import argparse
from contextlib import redirect_stdout
import importlib.metadata
from importlib.resources import files
import io
import json
import os
import pathlib
import pickle
import sys
from tempfile import TemporaryDirectory


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", default="CPU", choices=("CPU", "CUDA"))
    parser.add_argument("--device", default="0")
    args = parser.parse_args()

    if args.platform == "CPU":
        os.environ.update(
            JAX_PLATFORMS="cpu",
            CUDA_VISIBLE_DEVICES="",
            TF_NUM_INTRAOP_THREADS="2",
            TF_NUM_INTEROP_THREADS="1",
            OPENMM_CPU_THREADS="1",
        )
    else:
        os.environ.update(
            JAX_PLATFORMS="cuda",
            CUDA_VISIBLE_DEVICES=str(args.device),
            XLA_PYTHON_CLIENT_PREALLOCATE="false",
            TF_NUM_INTRAOP_THREADS="2",
            TF_NUM_INTEROP_THREADS="1",
        )

    import jax
    import jax.numpy as jnp
    from localcider.sequenceParameters import SequenceParameters
    import mdtraj
    import numpy as np
    import openmm
    from openmm import unit

    assert SequenceParameters("ACDEFGHIKLMNPQRSTVWY").get_length() == 20
    assert hasattr(jax, "tree_map"), f"JAX {jax.__version__} removed jax.tree_map required by AlphaFold2"
    assert float(jnp.sum(jnp.arange(4, dtype=jnp.float32))) == 6.0

    # 1. Verify CoDropleT + ColabFold/AlphaFold2 + CALVADOS + OpenABC versions & weights
    for dist_name in (
        "jax",
        "jaxlib",
        "dm-haiku",
        "numpy",
        "tensorflow-cpu",
        "colabfold",
        "alphafold-colabfold",
        "calvados",
        "openabc",
    ):
        _ = importlib.metadata.version(dist_name)

    from colabfold.alphafold.models import get_model_haiku_params
    from colabfold.batch import run as _colabfold_run  # noqa: F401
    from CoDropleT.run_model import SolubilityModel  # noqa: F401

    prefix = pathlib.Path(sys.prefix)
    af2_root = prefix / "opt" / "af2-data"
    model_path = af2_root / "params" / "params_model_3_ptm.npz"
    assert model_path.is_file(), f"Missing AF2 model_3_ptm weights: {model_path}"
    with np.load(model_path, allow_pickle=False) as arrays:
        assert len(arrays.files) == 267
    params = get_model_haiku_params(str(af2_root), "alphafold2_ptm", "3", to_jnp=False)
    assert len(params) > 100

    ckpt_path = prefix / "opt" / "codroplet" / "params" / "params.pkl"
    assert ckpt_path.is_file(), f"Missing CoDropleT checkpoint: {ckpt_path}"
    with ckpt_path.open("rb") as stream:
        checkpoint = pickle.load(stream)
    assert isinstance(checkpoint, dict) and len(checkpoint) > 1

    # 2. Verify parameter index for HPS / CALVADOS / Mpipi / MOFF
    ff_index_path = prefix / "opt" / "cg-forcefields" / "INDEX.json"
    assert ff_index_path.is_file(), f"Missing CG force-field index: {ff_index_path}"
    ff_index = json.loads(ff_index_path.read_text(encoding="utf-8"))
    for key in ("HPS-KR", "HPS-Urry", "Mpipi", "Mpipi-RNA", "MOFF", "CALVADOS2", "CALVADOS3", "pCALVADOS2", "C2RNA", "C2PEG"):
        assert key in ff_index and pathlib.Path(ff_index[key]).is_file(), f"Missing parameter file for {key}: {ff_index.get(key)}"
    calv_data = files("calvados").joinpath("data")
    for csv_name in ("residues_CALVADOS2.csv", "residues_CALVADOS3.csv", "residues_pCALVADOS2.csv", "residues_C2RNA.csv", "residues_C2PEG.csv"):
        assert calv_data.joinpath(csv_name).is_file(), f"Missing calvados/data/{csv_name}"

    # 3. Verify OpenABC HPS-Urry, HPS-KR, and Mpipi integration in OpenMM
    from openabc.forcefields import HPSModel, MpipiModel
    from openabc.forcefields.parsers import HPSParser, MpipiProteinParser
    from openabc.utils.helper_functions import build_straight_CA_chain, write_pdb

    platform = openmm.Platform.getPlatformByName(args.platform)
    props = {"Threads": "1"} if args.platform == "CPU" else {"DeviceIndex": "0"}

    with TemporaryDirectory(prefix="llps-gpu-probe-") as tmpdir:
        work = pathlib.Path(tmpdir)
        os.environ.setdefault("MPLCONFIGDIR", str(work / "mpl"))
        chain_pdb = work / "chain.pdb"
        write_pdb(build_straight_CA_chain("MASNDYTQQATQSYGAYPTQ"), str(chain_pdb))
        pdb_obj = openmm.app.PDBFile(str(chain_pdb))

        for scale in ("Urry", "KR"):
            hp = HPSParser(str(chain_pdb))
            hm = HPSModel()
            hm.append_mol(hp)
            hm.create_system(pdb_obj.getTopology(), use_pbc=True, box_a=12, box_b=12, box_c=12)
            hm.add_protein_bonds(force_group=1)
            hm.add_contacts(scale, mu=1, delta=0, force_group=2)
            hm.add_dh_elec(ldby=(0.795 * unit.nanometer), force_group=3)
            integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.01 * unit.picosecond)
            ctx = openmm.Context(hm.system, integ, platform, props)
            ctx.setPositions(pdb_obj.getPositions())
            integ.step(10)
            e_hps = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            assert np.isfinite(e_hps), f"Non-finite HPS-{scale} energy: {e_hps}"

        mp = MpipiProteinParser(str(chain_pdb))
        mm = MpipiModel()
        mm.append_mol(mp)
        mm.create_system(pdb_obj.getTopology(), use_pbc=True, box_a=12, box_b=12, box_c=12)
        mm.add_protein_bonds(force_group=1)
        mm.add_contacts(force_group=2)
        mm.add_dh_elec(ldby=(0.795 * unit.nanometer), force_group=3)
        integ_m = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.01 * unit.picosecond)
        ctx_m = openmm.Context(mm.system, integ_m, platform, props)
        ctx_m.setPositions(pdb_obj.getPositions())
        integ_m.step(10)
        e_mpipi = ctx_m.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        assert np.isfinite(e_mpipi), f"Non-finite Mpipi energy: {e_mpipi}"

        # 4. Verify CALVADOS 2 and CALVADOS 3 trajectory runs
        from calvados import sim
        from calvados.cfg import Components, Config

        for ff_tag in ("CALVADOS2", "CALVADOS3"):
            sub_work = work / ff_tag
            sub_work.mkdir()
            fasta = sub_work / "sequence.fasta"
            fasta.write_text(">probe\nRERRRR\n", encoding="utf-8")
            residues_csv = ff_index[ff_tag]
            Config(
                sysname="probe",
                box=[10, 10, 10],
                temp=298,
                ionic=0.15,
                pH=7.0,
                topol="grid",
                steps=40,
                wfreq=10,
                logfreq=10,
                platform=args.platform,
                threads=1,
                gpu_id=0,
                restart=None,
                report_potential_energy=True,
                random_number_seed=20261120,
            ).write(str(sub_work), name="config.yaml")
            components = Components(molecule_type="protein", nmol=2, ffasta=str(fasta), fresidues=str(residues_csv))
            components.add(name="probe", charge_termini="none", restraint=False)
            components.write(str(sub_work), name="components.yaml")
            buf = io.StringIO()
            with redirect_stdout(buf):
                sim.run(path=str(sub_work), fconfig="config.yaml", fcomponents="components.yaml")
            traj = mdtraj.load(str(sub_work / "probe.dcd"), top=str(sub_work / "top.pdb"))
            records = np.loadtxt(sub_work / "probe.log", ndmin=2, usecols=(0, 1))
            assert traj.n_frames == 4 and traj.n_atoms == 12 and np.isfinite(traj.xyz).all()
            assert np.isfinite(records[:, 1]).all()

    print(
        f"llps-gpu probe OK ({args.platform}: OpenMM, HPS-KR/Urry, CALVADOS 2/3, Mpipi, CoDropleT, AF2 model_3_ptm, JAX {jax.__version__})"
    )


if __name__ == "__main__":
    main()

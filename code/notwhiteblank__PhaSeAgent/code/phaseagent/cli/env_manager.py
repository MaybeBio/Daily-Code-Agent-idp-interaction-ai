"""PhaSeAgent 3-tier environment manager (`phaseagent env status|install|promote|gc`)."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

ENV_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
PROXY_ENV_KEYS = (
    "http_proxy",
    "https_proxy",
    "all_proxy",
    "no_proxy",
    "HTTP_PROXY",
    "HTTPS_PROXY",
    "ALL_PROXY",
    "NO_PROXY",
)
MINIFORGE_INSTALLER_URL = (
    "https://github.com/conda-forge/miniforge/releases/latest/download/"
    "Miniforge3-Linux-x86_64.sh"
)


@dataclass(frozen=True)
class EnvPaths:
    home: Path
    miniforge: Path
    rc_file: Path
    pkgs: Path
    global_envs: Path
    project_envs_root: Path
    scratch_envs: Path
    resources: Path
    config_file: Path


def get_phaseagent_home(home_override: str | Path | None = None) -> Path:
    if home_override is not None:
        return Path(home_override).expanduser().resolve()
    env_home = os.environ.get("PHASEAGENT_HOME", "").strip()
    if env_home:
        return Path(env_home).expanduser().resolve()
    return (Path.home() / ".local" / "share" / "phaseagent").resolve()


def resolve_paths(home_override: str | Path | None = None) -> EnvPaths:
    home = get_phaseagent_home(home_override)
    miniforge = home / "miniforge"
    return EnvPaths(
        home=home,
        miniforge=miniforge,
        rc_file=miniforge / ".condarc",
        pkgs=home / "pkgs",
        global_envs=home / "envs",
        project_envs_root=home / "project-envs",
        scratch_envs=home / "scratch-envs",
        resources=home / "resources",
        config_file=home / "config.json",
    )


def get_app_dir() -> Path:
    env_app = os.environ.get("PHASEAGENT_APP_DIR", "").strip()
    if env_app:
        return Path(env_app).expanduser().resolve()
    return Path(__file__).resolve().parents[2]


def get_catalog_path() -> Path:
    return get_app_dir() / "phaseagent" / "environments" / "catalog.json"


def load_catalog() -> dict[str, Any]:
    catalog_path = get_catalog_path()
    if not catalog_path.is_file():
        raise FileNotFoundError(f"Environment catalog not found: {catalog_path}")
    return json.loads(catalog_path.read_text(encoding="utf-8"))


def validate_env_name(name: str) -> str:
    if not ENV_NAME_RE.match(name):
        raise ValueError(f"Invalid environment name: {name!r}")
    return name


def find_project_id(start_dir: Path | None = None) -> str | None:
    """Walk upward from start_dir for `.phaseagent/project.json`, stopping at $HOME or mount boundary."""
    current = (start_dir or Path.cwd()).resolve()
    home_dir = Path.home().resolve()

    while True:
        project_file = current / ".phaseagent" / "project.json"
        if project_file.is_file():
            try:
                data = json.loads(project_file.read_text(encoding="utf-8"))
                project_id = data.get("project_id")
                if isinstance(project_id, str) and project_id.strip():
                    return project_id.strip()
            except (OSError, json.JSONDecodeError):
                return None
        if current == home_dir or current.parent == current:
            return None
        if os.path.ismount(current):
            return None
        current = current.parent


def load_env_install_config(paths: EnvPaths) -> dict[str, Any]:
    if not paths.config_file.is_file():
        return {}
    try:
        cfg = json.loads(paths.config_file.read_text(encoding="utf-8"))
        env_install = cfg.get("env_install")
        if isinstance(env_install, dict):
            return env_install
    except (OSError, json.JSONDecodeError):
        pass
    return {}


def should_disable_proxy(paths: EnvPaths, env: Mapping[str, str] | None = None) -> bool:
    source_env = env if env is not None else os.environ
    if source_env.get("PHASEAGENT_ENV_NO_PROXY", "").strip() == "1":
        return True
    return load_env_install_config(paths).get("disable_proxy") is True


def resolve_miniforge_url(paths: EnvPaths, env: Mapping[str, str] | None = None) -> str:
    source_env = env if env is not None else os.environ
    env_url = source_env.get("PHASEAGENT_MINIFORGE_URL", "").strip()
    if env_url:
        return env_url
    cfg_url = load_env_install_config(paths).get("miniforge_url")
    if isinstance(cfg_url, str) and cfg_url.strip():
        return cfg_url.strip()
    return MINIFORGE_INSTALLER_URL


def build_subprocess_env(
    paths: EnvPaths,
    base_env: Mapping[str, str] | None = None,
    *,
    r_libs_user: Path | None = None,
) -> dict[str, str]:
    """Build isolated environment for Miniforge/mamba/pip/R without touching ~/.condarc."""
    env = dict(base_env if base_env is not None else os.environ)
    env["PHASEAGENT_HOME"] = str(paths.home)
    env["MAMBA_ROOT_PREFIX"] = str(paths.miniforge)
    env["CONDA_PKGS_DIRS"] = str(paths.pkgs)
    env["CONDA_REGISTER_ENVS"] = "false"
    env["CONDARC"] = str(paths.rc_file)
    env["MAMBARC"] = str(paths.rc_file)
    env["PIP_CONFIG_FILE"] = os.devnull
    env.setdefault("PIP_NO_CACHE_DIR", "1")
    env.setdefault("PIP_RESUME_RETRIES", "15")
    env.setdefault("PIP_DEFAULT_TIMEOUT", "60")
    env["PYTHONNOUSERSITE"] = "1"
    env.pop("PHASEPRED_DATA_ROOT", None)
    cache_root = paths.home / "cache" if paths.home.is_dir() and os.access(paths.home, os.W_OK) else Path("/tmp/phaseagent-cache")
    for sub in ("matplotlib", "numba", "R"):
        try:
            (cache_root / sub).mkdir(parents=True, exist_ok=True)
        except OSError:
            cache_root = Path("/tmp/phaseagent-cache")
            break
    env.setdefault("XDG_CACHE_HOME", str(cache_root))
    env.setdefault("MPLCONFIGDIR", str(cache_root / "matplotlib"))
    env.setdefault("NUMBA_CACHE_DIR", str(cache_root / "numba"))
    env.setdefault("R_USER_CACHE_DIR", str(cache_root / "R"))
    env.setdefault("XDG_DATA_HOME", str(paths.resources))
    env.setdefault("PHASEAGENT_RESOURCES_ROOT", str(paths.resources))
    env.setdefault("PHASEAGENT_DATALAKE_ROOT", str(paths.resources / "datalake"))
    deepcoil_candidates = [
        paths.resources / "phasepred" / "envs" / "deepcoil",
        get_app_dir() / "PhaSePred" / ".external_envs" / "deepcoil",
    ]
    for candidate in deepcoil_candidates:
        if candidate.exists():
            env.setdefault("DEEPCOIL_ENV_PREFIX", str(candidate))
            break
    if r_libs_user is not None:
        env["R_LIBS_USER"] = str(r_libs_user)
    pip_index_url = load_env_install_config(paths).get("pip_index_url")
    if isinstance(pip_index_url, str) and pip_index_url.strip():
        env.setdefault("PIP_INDEX_URL", pip_index_url.strip())
    if should_disable_proxy(paths, env):
        for key in PROXY_ENV_KEYS:
            env.pop(key, None)
        env["NO_PROXY"] = "*"
        env["no_proxy"] = "*"
    return env


def ensure_isolated_rc_file(paths: EnvPaths) -> Path:
    paths.miniforge.mkdir(parents=True, exist_ok=True)
    paths.pkgs.mkdir(parents=True, exist_ok=True)
    lines = [
        "channels:",
        "  - conda-forge",
        "  - bioconda",
        "channel_priority: flexible",
        "register_envs: false",
        "pkgs_dirs:",
        f"  - {paths.pkgs}",
        "envs_dirs:",
        f"  - {paths.global_envs}",
    ]
    custom_channels = load_env_install_config(paths).get("conda_custom_channels")
    if isinstance(custom_channels, dict) and custom_channels:
        valid_pairs = [
            (str(k).strip(), str(v).strip())
            for k, v in custom_channels.items()
            if str(k).strip() and str(v).strip()
        ]
        if valid_pairs:
            lines.append("custom_channels:")
            for channel, mirror_url in valid_pairs:
                lines.append(f"  {channel}: {mirror_url}")
    paths.rc_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return paths.rc_file


def find_mamba_binary(paths: EnvPaths) -> Path | None:
    for rel in ("bin/mamba", "condabin/mamba", "bin/micromamba", "bin/conda"):
        candidate = paths.miniforge / rel
        if candidate.is_file():
            return candidate
    return None


def ensure_miniforge(paths: EnvPaths, *, dry_run: bool = False) -> Path:
    """Ensure dedicated Miniforge exists under $PHASEAGENT_HOME/miniforge (never runs conda init)."""
    existing = find_mamba_binary(paths)
    if existing is not None:
        ensure_isolated_rc_file(paths)
        return existing

    installer_path = paths.home / "tmp" / "Miniforge3-Linux-x86_64.sh"
    if dry_run:
        return paths.miniforge / "bin" / "mamba"

    paths.home.mkdir(parents=True, exist_ok=True)
    installer_path.parent.mkdir(parents=True, exist_ok=True)
    sub_env = build_subprocess_env(paths)

    if not installer_path.is_file():
        curl = shutil.which("curl")
        if not curl:
            raise RuntimeError("curl is required to download Miniforge3 installer")
        part_path = installer_path.with_suffix(".sh.part")
        if part_path.exists():
            part_path.unlink()
        subprocess.run(
            [curl, "-fsSL", resolve_miniforge_url(paths, sub_env), "-o", str(part_path)],
            env=sub_env,
            check=True,
        )
        part_path.replace(installer_path)

    # -b: batch mode (never runs conda init, never modifies ~/.bashrc or ~/.condarc)
    subprocess.run(
        ["bash", str(installer_path), "-b", "-u", "-p", str(paths.miniforge)],
        env=sub_env,
        check=True,
    )
    ensure_isolated_rc_file(paths)
    mamba = find_mamba_binary(paths)
    if mamba is None:
        raise RuntimeError(f"Miniforge installed at {paths.miniforge} but mamba binary was not found")
    return mamba


def resolve_tier_dir(
    paths: EnvPaths,
    tier: str,
    project_id: str | None = None,
) -> Path:
    if tier == "global":
        return paths.global_envs
    if tier == "project":
        pid = project_id or find_project_id()
        if not pid:
            raise ValueError("Project tier requested but no .phaseagent/project.json found (pass --project-id)")
        return paths.project_envs_root / pid
    if tier == "scratch":
        return paths.scratch_envs
    raise ValueError(f"Unknown tier: {tier!r}")


def resolve_env_prefix(
    paths: EnvPaths,
    name: str,
    *,
    tier: str | None = None,
    project_id: str | None = None,
) -> tuple[str, Path]:
    """Resolve an environment prefix with priority: scratch > project > global."""
    validate_env_name(name)
    if tier is not None:
        return tier, resolve_tier_dir(paths, tier, project_id) / name

    pid = project_id or find_project_id()
    candidates: list[tuple[str, Path]] = [("scratch", paths.scratch_envs / name)]
    if pid:
        candidates.append(("project", paths.project_envs_root / pid / name))
    candidates.append(("global", paths.global_envs / name))

    for t, prefix in candidates:
        if prefix.exists():
            return t, prefix
    return "global", paths.global_envs / name


def create_python_overlay(
    base_prefix: Path,
    overlay_prefix: Path,
    *,
    packages: Sequence[str] = (),
    paths: EnvPaths | None = None,
) -> Path:
    """Create a Python venv --system-site-packages overlay locked against base constraints.txt."""
    base_python = base_prefix / "bin" / "python"
    if not base_python.is_file():
        raise FileNotFoundError(f"Base Python not found in {base_prefix}")

    overlay_prefix.mkdir(parents=True, exist_ok=True)
    resolved_paths = paths or resolve_paths()
    sub_env = build_subprocess_env(resolved_paths)

    subprocess.run(
        [str(base_python), "-m", "venv", "--system-site-packages", str(overlay_prefix)],
        env=sub_env,
        check=True,
    )

    constraints_file = overlay_prefix / "constraints.txt"
    freeze_out = subprocess.check_output(
        [str(base_python), "-m", "pip", "freeze", "--exclude-editable"],
        env=sub_env,
        text=True,
    )
    filtered_lines = [
        line for line in freeze_out.splitlines() if line.strip() and " @ file://" not in line and not line.startswith("-e ")
    ]
    constraints_file.write_text("\n".join(filtered_lines) + ("\n" if filtered_lines else ""), encoding="utf-8")

    if packages:
        overlay_pip = overlay_prefix / "bin" / "pip"
        subprocess.run(
            [str(overlay_pip), "install", "-c", str(constraints_file), *packages],
            env=sub_env,
            check=True,
        )

    manifest = {
        "kind": "python-overlay",
        "base_prefix": str(base_prefix),
        "constraints_file": str(constraints_file),
        "created_at": time.time(),
    }
    (overlay_prefix / ".env-manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (overlay_prefix / ".env-manifest.md").write_text(
        f"# Overlay: {overlay_prefix.name}\n- kind: python-overlay\n- base: {base_prefix}\n",
        encoding="utf-8",
    )
    return overlay_prefix


def create_r_overlay(overlay_prefix: Path) -> Path:
    """Create an R_LIBS_USER overlay directory for project/scratch R packages."""
    r_lib = overlay_prefix / "r-lib"
    r_lib.mkdir(parents=True, exist_ok=True)
    manifest = {
        "kind": "r-overlay",
        "r_libs_user": str(r_lib),
        "created_at": time.time(),
    }
    (overlay_prefix / ".env-manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (overlay_prefix / ".env-manifest.md").write_text(
        f"# R Overlay: {overlay_prefix.name}\n- R_LIBS_USER: {r_lib}\n",
        encoding="utf-8",
    )
    return r_lib


def run_probe(
    paths: EnvPaths,
    name: str,
    prefix: Path,
    *,
    probe_path: Path | None = None,
) -> tuple[bool, str]:
    """Execute the environment probe via mamba run (or direct prefix python if mamba absent)."""
    if probe_path is None:
        catalog = load_catalog()
        entry = catalog.get("environments", {}).get(name)
        if not entry or not entry.get("probe"):
            return True, "No probe configured"
        probe_path = get_app_dir() / "phaseagent" / "environments" / entry["probe"]

    if not probe_path.is_file():
        return False, f"Probe file not found: {probe_path}"

    mamba = find_mamba_binary(paths)
    r_lib = prefix / "r-lib"
    sub_env = build_subprocess_env(paths, r_libs_user=r_lib if r_lib.is_dir() else None)

    if mamba is not None:
        cmd = [str(mamba), "run", "-p", str(prefix), "python", str(probe_path)]
    else:
        py = prefix / "bin" / "python"
        if not py.is_file():
            return False, f"Neither mamba nor {py} found"
        cmd = [str(py), str(probe_path)]

    proc = subprocess.run(cmd, env=sub_env, capture_output=True, text=True)
    output = (proc.stdout or "") + (proc.stderr or "")
    return proc.returncode == 0, output.strip()


def expand_install_targets(targets: Sequence[str], catalog: dict[str, Any]) -> list[str]:
    tiers = catalog.get("tiers", {})
    envs = catalog.get("environments", {})
    expanded: list[str] = []
    for target in targets:
        if target in tiers:
            for item in tiers[target]:
                if item not in expanded:
                    expanded.append(item)
        elif target in envs:
            if target not in expanded:
                expanded.append(target)
        else:
            raise ValueError(f"Unknown environment or tier preset: {target!r}")
    return expanded


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _site_packages_dir(prefix: Path) -> Path:
    matches = sorted((prefix / "lib").glob("python*/site-packages"))
    if not matches:
        raise FileNotFoundError(f"No site-packages directory found under {prefix / 'lib'}")
    return matches[0]


def _verify_vendor_archive(vendor_dir: Path, filename: str, manifest: Mapping[str, Any]) -> Path:
    archive = vendor_dir / filename
    if not archive.is_file():
        raise FileNotFoundError(f"Required vendor archive missing: {archive}")
    expected = (manifest.get(filename) or {}).get("sha256")
    if expected:
        actual = _sha256_file(archive)
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch for {archive}: {actual} != {expected}")
    return archive


def _pip_install_local(python_bin: Path, target: Path, sub_env: Mapping[str, str]) -> None:
    subprocess.run(
        [
            str(python_bin),
            "-I",
            "-m",
            "pip",
            "install",
            "--no-index",
            "--no-deps",
            "--no-build-isolation",
            str(target),
        ],
        env=dict(sub_env),
        check=True,
    )


def provision_pool_extras(
    paths: EnvPaths,
    name: str,
    prefix: Path,
    sub_env: Mapping[str, str],
) -> None:
    """Layer pinned source/checkpoint packages into official LLPS pools without copying legacy envs."""
    if name not in ("llps-cpu", "llps-motif", "llps-gpu"):
        return

    app_dir = get_app_dir()
    vendor_dir = paths.resources / "llps-vendor"
    manifest_file = vendor_dir / "manifest.json"
    manifest: dict[str, Any] = (
        json.loads(manifest_file.read_text(encoding="utf-8")) if manifest_file.is_file() else {}
    )
    python_bin = prefix / "bin" / "python"
    site_pkgs = _site_packages_dir(prefix)

    if name == "llps-motif":
        pm_tar = _verify_vendor_archive(vendor_dir, "phasemotif-4c7c289.tar.gz", manifest)
        with tempfile.TemporaryDirectory(prefix="phaseagent-phasemotif-") as tmp:
            with tarfile.open(pm_tar, "r:gz") as tf:
                tf.extractall(tmp)
            extracted = next(Path(tmp).iterdir())
            _pip_install_local(python_bin, extracted, sub_env)
        return

    if name == "llps-cpu":
        catgranule_src = app_dir / "PhaSePred" / "packages" / "catgranule"
        phasepred_src = app_dir / "PhaSePred"
        if catgranule_src.is_dir():
            _pip_install_local(python_bin, catgranule_src, sub_env)
        if phasepred_src.is_dir():
            _pip_install_local(python_bin, phasepred_src, sub_env)

        afrc_tar = _verify_vendor_archive(vendor_dir, "afrc-0.4.2.tar.gz", manifest)
        finches_tar = _verify_vendor_archive(vendor_dir, "finches-src.tar.gz", manifest)
        mobidb_tar = _verify_vendor_archive(vendor_dir, "mobidb-lite-4.0.0-2b97a28.tar.gz", manifest)

        _pip_install_local(python_bin, afrc_tar, sub_env)
        with tempfile.TemporaryDirectory(prefix="phaseagent-finches-") as tmp:
            with tarfile.open(finches_tar, "r:gz") as tf:
                tf.extractall(tmp)
            extracted = next(Path(tmp).iterdir())
            _pip_install_local(python_bin, extracted, sub_env)

        opt_dir = prefix / "opt"
        mobidb_dst = opt_dir / "mobidb-lite-src"
        if mobidb_dst.exists():
            shutil.rmtree(mobidb_dst)
        opt_dir.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="phaseagent-mobidb-") as tmp:
            with tarfile.open(mobidb_tar, "r:gz") as tf:
                tf.extractall(tmp)
            extracted = next(Path(tmp).iterdir())
            shutil.move(str(extracted), str(mobidb_dst))
        bin_tree = mobidb_dst / "src" / "mobidb_lite" / "bin"
        if bin_tree.is_dir():
            for item in bin_tree.rglob("*"):
                if item.is_file() and item.suffix not in (".py", ".txt", ".md", ".json", ".dat", ".model"):
                    item.chmod(item.stat().st_mode | 0o111)
        (site_pkgs / "mobidb-lite.pth").write_text(f"{mobidb_dst / 'src'}\n", encoding="utf-8")
        wrapper = prefix / "bin" / "mobidb_lite.py"
        wrapper.write_text(
            f"#!{python_bin}\n"
            "import runpy, sys\n"
            f"sys.path.insert(0, {str(mobidb_dst / 'src')!r})\n"
            "runpy.run_module('mobidb_lite', run_name='__main__')\n",
            encoding="utf-8",
        )
        wrapper.chmod(0o755)
        return

    if name == "llps-gpu":
        colabfold_tar = _verify_vendor_archive(vendor_dir, "colabfold-distmats-3f243bd-patched.tar.gz", manifest)
        af_tar = _verify_vendor_archive(vendor_dir, "alphafold-colabfold-1d13d78.tar.gz", manifest)
        codroplet_tar = _verify_vendor_archive(vendor_dir, "codroplet-b6429d3.tar.gz", manifest)
        calvados_tar = _verify_vendor_archive(vendor_dir, "CALVADOS-0.7.0.tar.gz", manifest)
        openabc_whl = _verify_vendor_archive(vendor_dir, "openabc-1.0.7-py3-none-any.whl", manifest)

        _pip_install_local(python_bin, openabc_whl, sub_env)
        wf_file = site_pkgs / "openabc" / "forcefields" / "functional_terms" / "nonbonded_terms.py"
        wf_src = wf_file.read_text(encoding="utf-8")
        wf_old = "g2=(({cutoff_to_sigma_ratio}*sigma_wf/r)^(2*mu_wf)-1)^(2*nu_wf);"
        wf_new = "g2=(max(1e-12, ({cutoff_to_sigma_ratio}*sigma_wf/r)^(2*mu_wf)-1))^(2*nu_wf);"
        if wf_old in wf_src:
            import py_compile

            wf_file.write_text(wf_src.replace(wf_old, wf_new, 1), encoding="utf-8")
            py_compile.compile(str(wf_file), doraise=True)
        elif wf_new not in wf_src:
            raise RuntimeError(f"Expected Wang-Frenkel expression not found in {wf_file}")

        opt_dir = prefix / "opt"
        cg_ff_dir = opt_dir / "cg-forcefields"
        if cg_ff_dir.exists():
            shutil.rmtree(cg_ff_dir)
        (cg_ff_dir / "calvados").mkdir(parents=True, exist_ok=True)
        (cg_ff_dir / "openabc").mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory(prefix="phaseagent-llps-gpu-") as tmp:
            tmp_root = Path(tmp)
            for idx, archive in enumerate((af_tar, colabfold_tar)):
                sub = tmp_root / f"pkg_{idx}"
                sub.mkdir()
                with tarfile.open(archive, "r:gz") as tf:
                    tf.extractall(sub)
                _pip_install_local(python_bin, next(sub.iterdir()), sub_env)

            calv_sub = tmp_root / "calvados"
            calv_sub.mkdir()
            with tarfile.open(calvados_tar, "r:gz") as tf:
                tf.extractall(calv_sub)
            calv_dir = next(calv_sub.iterdir())
            calv_data_src = calv_dir / "calvados" / "data"
            extra_calvados_tables = {
                "residues_CALVADOS2.csv": calv_dir / "examples" / "single_IDR" / "input" / "residues_CALVADOS2.csv",
                "residues_CALVADOS3.csv": calv_dir / "examples" / "single_MDP" / "input" / "residues_CALVADOS3.csv",
                "residues_pCALVADOS2.csv": calv_dir / "examples" / "single_pIDR" / "input" / "residues_pCALVADOS2.csv",
                "residues_C2RNA.csv": calv_dir / "examples" / "single_RNA" / "residues_C2RNA.csv",
                "residues_C2PEG.csv": calv_dir / "examples" / "slab_IDR_PEG" / "input" / "residues_C2PEG.csv",
            }
            for dst_name, src_csv in extra_calvados_tables.items():
                if src_csv.is_file():
                    shutil.copy2(src_csv, calv_data_src / dst_name)
                    shutil.copy2(src_csv, cg_ff_dir / "calvados" / dst_name)

            setup_py = calv_dir / "setup.py"
            setup_lines = setup_py.read_text(encoding="utf-8").splitlines()
            cleaned = [
                ln
                for ln in setup_lines
                if "raw.githubusercontent.com/fpesceKU/BLOCKING" not in ln
                and not ln.strip().startswith(("subprocess.run(", "try:", "except FileNotFoundError:"))
            ]
            setup_py.write_text("\n".join(cleaned) + "\n", encoding="utf-8")
            _pip_install_local(python_bin, calv_dir, sub_env)

        openabc_params = site_pkgs / "openabc" / "forcefields" / "parameters"
        for fname in (
            "HPS_KR_parameters.csv",
            "HPS_Urry_parameters.csv",
            "Mpipi_parameters.csv",
            "MOFF_contact_parameters.csv",
            "lammps_Mpipi_RNA.in",
        ):
            src_param = openabc_params / fname
            if src_param.is_file():
                shutil.copy2(src_param, cg_ff_dir / "openabc" / fname)

        (cg_ff_dir / "INDEX.json").write_text(
            json.dumps(
                {
                    "HPS-KR": str(cg_ff_dir / "openabc" / "HPS_KR_parameters.csv"),
                    "HPS-Urry": str(cg_ff_dir / "openabc" / "HPS_Urry_parameters.csv"),
                    "Mpipi": str(cg_ff_dir / "openabc" / "Mpipi_parameters.csv"),
                    "Mpipi-RNA": str(cg_ff_dir / "openabc" / "lammps_Mpipi_RNA.in"),
                    "MOFF": str(cg_ff_dir / "openabc" / "MOFF_contact_parameters.csv"),
                    "CALVADOS2": str(cg_ff_dir / "calvados" / "residues_CALVADOS2.csv"),
                    "CALVADOS3": str(cg_ff_dir / "calvados" / "residues_CALVADOS3.csv"),
                    "pCALVADOS2": str(cg_ff_dir / "calvados" / "residues_pCALVADOS2.csv"),
                    "C2RNA": str(cg_ff_dir / "calvados" / "residues_C2RNA.csv"),
                    "C2PEG": str(cg_ff_dir / "calvados" / "residues_C2PEG.csv"),
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

        cod_dst = opt_dir / "codroplet"
        if cod_dst.exists():
            shutil.rmtree(cod_dst)
        opt_dir.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="phaseagent-codroplet-") as tmp:
            with tarfile.open(codroplet_tar, "r:gz") as tf:
                tf.extractall(tmp)
            shutil.move(str(next(Path(tmp).iterdir())), str(cod_dst))
        (site_pkgs / "codroplet-source.pth").write_text(f"{cod_dst}\n", encoding="utf-8")

        af2_link = opt_dir / "af2-data"
        af2_target = (
            paths.resources / "alphafold2"
            if (paths.resources / "alphafold2" / "params" / "params_model_3_ptm.npz").is_file()
            else app_dir / "resources" / "models" / "alphafold2"
        )
        if af2_link.is_symlink() or af2_link.exists():
            af2_link.unlink()
        af2_link.symlink_to(af2_target, target_is_directory=True)


def install_pool(
    paths: EnvPaths,
    name: str,
    *,
    tier: str = "global",
    project_id: str | None = None,
    dry_run: bool = False,
    skip_probe: bool = False,
    update: bool = False,
) -> dict[str, Any]:
    validate_env_name(name)
    catalog = load_catalog()
    entry = catalog.get("environments", {}).get(name)
    if not entry:
        raise ValueError(f"Environment {name!r} is not in catalog.json")

    recipe_path = get_app_dir() / "phaseagent" / "environments" / entry["recipe"]
    if not recipe_path.is_file():
        raise FileNotFoundError(f"Recipe not found: {recipe_path}")

    target_root = resolve_tier_dir(paths, tier, project_id)
    prefix = target_root / name
    mamba = ensure_miniforge(paths, dry_run=dry_run)
    ensure_isolated_rc_file(paths)

    use_update = bool(update and (prefix / "conda-meta").is_dir())
    action = "update" if use_update else "create"
    cmd = [
        str(mamba),
        "env",
        action,
        "--rc-file",
        str(paths.rc_file),
        "-y",
        "-p",
        str(prefix),
        "-f",
        str(recipe_path),
    ]
    if dry_run:
        return {"name": name, "tier": tier, "prefix": str(prefix), "action": action, "command": cmd, "dry_run": True}

    target_root.mkdir(parents=True, exist_ok=True)
    pip_tmp = Path("/tmp/phaseagent-pip-tmp")
    pip_tmp.mkdir(parents=True, exist_ok=True)
    sub_env = build_subprocess_env(paths)
    sub_env["TMPDIR"] = str(pip_tmp)
    backup_prefix: Path | None = None
    if not use_update and prefix.exists():
        backup_prefix = target_root / f".{name}.prev-{int(time.time())}"
        shutil.move(str(prefix), str(backup_prefix))

    try:
        subprocess.run(cmd, env=sub_env, check=True)
        provision_pool_extras(paths, name, prefix, sub_env)

        probe_ok = True
        probe_output = "skipped"
        if not skip_probe:
            probe_ok, probe_output = run_probe(paths, name, prefix)
            if not probe_ok:
                raise RuntimeError(f"Probe failed for {name}:\n{probe_output}")

        (prefix / ".env-manifest.md").write_text(
            f"# {name}\n- tier: {tier}\n- recipe: {entry['recipe']}\n- probe: {'ok' if probe_ok else 'failed'}\n",
            encoding="utf-8",
        )
    except Exception:
        if backup_prefix is not None and backup_prefix.exists():
            if prefix.exists():
                failed_prefix = target_root / f".{name}.failed-{int(time.time())}"
                shutil.move(str(prefix), str(failed_prefix))
            shutil.move(str(backup_prefix), str(prefix))
        raise

    if backup_prefix is not None and backup_prefix.exists():
        shutil.rmtree(backup_prefix, ignore_errors=True)

    return {
        "name": name,
        "tier": tier,
        "prefix": str(prefix),
        "probe_ok": probe_ok,
        "probe_output": probe_output,
    }


def promote_env(
    paths: EnvPaths,
    name: str,
    *,
    to_tier: str,
    from_tier: str | None = None,
    project_id: str | None = None,
) -> dict[str, str]:
    """Zero-reinstall promotion of an environment across tiers (scratch -> project|global, project -> global)."""
    validate_env_name(name)
    if to_tier not in ("project", "global"):
        raise ValueError(f"Invalid promotion target tier: {to_tier!r}")

    if from_tier is not None:
        src_tier = from_tier
        src_prefix = resolve_tier_dir(paths, src_tier, project_id) / name
    else:
        pid = project_id or find_project_id()
        if (paths.scratch_envs / name).exists():
            src_tier, src_prefix = "scratch", paths.scratch_envs / name
        elif pid and (paths.project_envs_root / pid / name).exists():
            src_tier, src_prefix = "project", paths.project_envs_root / pid / name
        else:
            raise FileNotFoundError(f"Environment {name!r} not found in scratch-envs or project-envs")

    if not src_prefix.exists():
        raise FileNotFoundError(f"Source environment does not exist: {src_prefix}")
    if src_tier == to_tier:
        raise ValueError(f"Environment {name!r} is already in {to_tier} tier")

    dst_root = resolve_tier_dir(paths, to_tier, project_id)
    dst_root.mkdir(parents=True, exist_ok=True)
    dst_prefix = dst_root / name
    if dst_prefix.exists():
        raise FileExistsError(f"Destination environment already exists: {dst_prefix}")

    shutil.move(str(src_prefix), str(dst_prefix))
    manifest_file = dst_prefix / ".env-manifest.json"
    if manifest_file.is_file():
        try:
            data = json.loads(manifest_file.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            data = {}
    else:
        data = {}
    data["promoted_from"] = src_tier
    data["tier"] = to_tier
    data["promoted_at"] = time.time()
    manifest_file.write_text(json.dumps(data, indent=2), encoding="utf-8")

    return {
        "name": name,
        "from_tier": src_tier,
        "to_tier": to_tier,
        "from_path": str(src_prefix),
        "to_path": str(dst_prefix),
    }


def gc_scratch_envs(
    paths: EnvPaths,
    *,
    name: str | None = None,
    older_than_days: float | None = None,
    dry_run: bool = False,
) -> list[str]:
    """Remove temporary environments from $PHASEAGENT_HOME/scratch-envs/."""
    if not paths.scratch_envs.is_dir():
        return []

    now = time.time()
    removed: list[str] = []
    for entry in sorted(paths.scratch_envs.iterdir(), key=lambda p: p.name):
        if not entry.is_dir() or entry.name.startswith("."):
            continue
        if name is not None and entry.name != name:
            continue
        if older_than_days is not None:
            age_days = (now - entry.stat().st_mtime) / 86400.0
            if age_days < older_than_days:
                continue
        if not dry_run:
            shutil.rmtree(entry)
        removed.append(entry.name)
    return removed


def collect_status(paths: EnvPaths, *, project_id: str | None = None) -> dict[str, Any]:
    catalog = load_catalog()
    pid = project_id or find_project_id()
    mamba = find_mamba_binary(paths)

    global_list = []
    for env_name, meta in catalog.get("environments", {}).items():
        prefix = paths.global_envs / env_name
        global_list.append(
            {
                "name": env_name,
                "tier": meta.get("tier"),
                "path": str(prefix),
                "installed": prefix.is_dir(),
                "verified": (prefix / ".env-manifest.md").is_file(),
            }
        )

    if paths.global_envs.is_dir():
        known = set(catalog.get("environments", {}).keys())
        for entry in sorted(paths.global_envs.iterdir(), key=lambda p: p.name):
            if entry.is_dir() and not entry.name.startswith(".") and entry.name not in known:
                global_list.append(
                    {
                        "name": entry.name,
                        "tier": "user-global",
                        "path": str(entry),
                        "installed": True,
                        "verified": (entry / ".env-manifest.md").is_file(),
                    }
                )

    project_list = []
    if pid and (paths.project_envs_root / pid).is_dir():
        for entry in sorted((paths.project_envs_root / pid).iterdir(), key=lambda p: p.name):
            if entry.is_dir():
                project_list.append({"name": entry.name, "path": str(entry)})

    scratch_list = []
    if paths.scratch_envs.is_dir():
        for entry in sorted(paths.scratch_envs.iterdir(), key=lambda p: p.name):
            if entry.is_dir():
                scratch_list.append({"name": entry.name, "path": str(entry)})

    return {
        "phaseagent_home": str(paths.home),
        "miniforge": str(paths.miniforge),
        "mamba": str(mamba) if mamba else None,
        "proxy_disabled": should_disable_proxy(paths),
        "project_id": pid,
        "global": global_list,
        "project": project_list,
        "scratch": scratch_list,
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="phaseagent env", description="Manage PhaSeAgent 3-tier environments")
    parser.add_argument("--home", default=None, help="Override PHASEAGENT_HOME")
    parser.add_argument("--project-id", default=None, help="Explicit project_id override")
    parser.add_argument("--no-proxy", action="store_true", help="Strip proxy env vars and force direct downloads")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_status = sub.add_parser("status", help="Show Miniforge and 3-tier environment status")
    p_status.add_argument("--json", action="store_true", help="Output JSON")

    p_install = sub.add_parser("install", help="Install or update official pool(s) or tier preset")
    p_install.add_argument("targets", nargs="+", help="Pool names or tier presets (core, llps, llps-gpu, chem, omics, all)")
    p_install.add_argument("--tier", choices=("global", "project", "scratch"), default="global")
    p_install.add_argument("--update", action="store_true", help="Update existing prefix in place when already installed")
    p_install.add_argument("--dry-run", action="store_true")
    p_install.add_argument("--skip-probe", action="store_true")

    p_check = sub.add_parser("check", help="Run functional probes on installed pool(s)")
    p_check.add_argument("targets", nargs="*", default=["all"], help="Pool names or tier presets (default: all)")
    p_check.add_argument("--json", action="store_true", help="Output JSON")
    p_check.add_argument("--predict", action="store_true", help="Also run end-to-end human PhaSePred on llps-cpu")

    p_promote = sub.add_parser("promote", help="Zero-reinstall promote an environment to project or global tier")
    p_promote.add_argument("name", help="Environment name")
    p_promote.add_argument("--to", dest="to_tier", choices=("project", "global"), required=True)
    p_promote.add_argument("--from", dest="from_tier", choices=("scratch", "project"), default=None)

    p_gc = sub.add_parser("gc", help="Clean up temporary scratch environments")
    p_gc.add_argument("--name", default=None, help="Specific scratch environment to remove")
    p_gc.add_argument("--older-than", type=float, default=None, help="Only remove envs older than N days")
    p_gc.add_argument("--dry-run", action="store_true")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    if args.no_proxy:
        os.environ["PHASEAGENT_ENV_NO_PROXY"] = "1"
    paths = resolve_paths(args.home)

    if args.subcommand == "status":
        data = collect_status(paths, project_id=args.project_id)
        if args.json:
            print(json.dumps(data, indent=2, ensure_ascii=False))
            return 0
        print(f"PHASEAGENT_HOME: {data['phaseagent_home']}")
        print(f"Miniforge:       {data['miniforge']} ({'ready' if data['mamba'] else 'not installed'})")
        print(f"Proxy policy:    {'disabled' if data['proxy_disabled'] else 'inherit'}")
        print(f"Project ID:      {data['project_id'] or '(none)'}")
        print("\nGlobal pools:")
        for item in data["global"]:
            state = "installed" if item["installed"] else "missing"
            print(f"  - {item['name']:14s} [{state}] {item['path']}")
        if data["project"]:
            print("\nProject environments:")
            for item in data["project"]:
                print(f"  - {item['name']:14s} {item['path']}")
        if data["scratch"]:
            print("\nScratch environments:")
            for item in data["scratch"]:
                print(f"  - {item['name']:14s} {item['path']}")
        return 0

    if args.subcommand == "install":
        catalog = load_catalog()
        targets = expand_install_targets(args.targets, catalog)
        results = [
            install_pool(
                paths,
                target,
                tier=args.tier,
                project_id=args.project_id,
                dry_run=args.dry_run,
                skip_probe=args.skip_probe,
                update=args.update,
            )
            for target in targets
        ]
        print(json.dumps(results, indent=2, ensure_ascii=False))
        return 0

    if args.subcommand == "check":
        catalog = load_catalog()
        targets = expand_install_targets(args.targets or ["all"], catalog)
        if args.predict and "llps-cpu" not in targets:
            parser.error("--predict requires llps-cpu")
        results = []
        any_failed = False
        for target in targets:
            tier, prefix = resolve_env_prefix(paths, target, project_id=args.project_id)
            if not prefix.is_dir():
                any_failed = True
                results.append({"name": target, "tier": tier, "path": str(prefix), "ok": False, "output": "missing"})
                continue
            ok, output = run_probe(paths, target, prefix)
            if ok and args.predict and target == "llps-cpu":
                probe = get_app_dir() / "phaseagent" / "environments" / "probes" / "phasepred-e2e.py"
                ok, prediction_output = run_probe(paths, target, prefix, probe_path=probe)
                output = "\n".join((output, prediction_output)).strip()
            if not ok:
                any_failed = True
            results.append({"name": target, "tier": tier, "path": str(prefix), "ok": ok, "output": output})
        if args.json:
            print(json.dumps(results, indent=2, ensure_ascii=False))
        else:
            for item in results:
                status = "OK" if item["ok"] else "FAIL"
                print(f"[{status}] {item['name']:16s} ({item['tier']}) -> {item['output']}")
        return 1 if any_failed else 0

    if args.subcommand == "promote":
        result = promote_env(
            paths,
            args.name,
            to_tier=args.to_tier,
            from_tier=args.from_tier,
            project_id=args.project_id,
        )
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 0

    if args.subcommand == "gc":
        removed = gc_scratch_envs(
            paths,
            name=args.name,
            older_than_days=args.older_than,
            dry_run=args.dry_run,
        )
        print(json.dumps({"removed": removed, "dry_run": args.dry_run}, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())

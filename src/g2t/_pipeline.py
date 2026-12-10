"""Pipeline orchestrator — calls step functions directly (no subprocess)."""

from __future__ import annotations

import importlib
import json
import logging
import platform
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from g2t.manifest import StepManifest, sha256_file
from g2t.runlog import redact_argv
from g2t.utils import is_valid_output

logger = logging.getLogger("g2t.run")


@dataclass
class PipelineResult:
    success: bool
    output_dir: str
    steps_completed: int = 0
    final_output: str = ""
    elapsed: float = 0.0
    log: list[str] = field(default_factory=list)


def _run_step(
    *,
    step_num: int | str,
    skip: bool,
    resume: bool,
    output_path: Path,
    module_path: str,
    func_name: str,
    kwargs: dict,
    quiet: bool,
    log_lines: list[str],
    fallback_dir: Path | None = None,
    fallback_glob: str | None = None,
    manifest: StepManifest | None = None,
    inputs: list[tuple[Path, bool]] | None = None,
) -> str | None:
    """Run a single pipeline step.

    Returns an error message string on failure, None on success.
    Raises FileNotFoundError if fallback check fails.
    """
    if skip:
        if fallback_dir and fallback_glob and not is_valid_output(output_path):
            _find_fallback(fallback_dir, fallback_glob, output_path, f"Step {step_num}")
        return None

    why = None
    if resume and is_valid_output(output_path) and manifest is not None:
        why = manifest.why_not(step_num, output_path, inputs or [])
        if why:
            msg = f"Step {step_num}: --resume cannot reuse {output_path}: {why}; running it again"
            log_lines.append(msg)
            logger.info(msg)
    if resume and is_valid_output(output_path) and why is None:
        msg = f"Step {step_num} skipped (resume): {output_path}"
        log_lines.append(msg)
        logger.info(msg)
    else:
        logger.info("Step %s: %s ...", step_num, module_path.rsplit(".", 1)[-1])
        mod = importlib.import_module(module_path)
        step_func = getattr(mod, func_name)
        result = step_func(**kwargs)
        if not result.success:
            why = getattr(result, "error", "")
            detail = getattr(result, "output_file", "")
            return f"Step {step_num} failed" + (f": {why}" if why else "") + (f" ({detail})" if detail else "")
        msg = f"Step {step_num} done: {output_path} ({result.rows} rows, {result.elapsed:.1f}s)"
        log_lines.append(msg)
        logger.info(msg)
        if manifest is not None and is_valid_output(output_path):
            manifest.record(step_num, output_path, inputs or [])

    if fallback_dir and fallback_glob and not is_valid_output(output_path):
        _find_fallback(fallback_dir, fallback_glob, output_path, f"Step {step_num}")
    return None


def _sha256(path: str) -> str:
    return sha256_file(path)


def _write_run_record(out_root: Path, prov: dict[str, Any]) -> None:
    (out_root / "g2t_run.json").write_text(json.dumps(prov, indent=1, default=str), encoding="utf-8")


def _mark_run(out_root: Path, status: str, error: str | None = None) -> None:
    """Set ``status`` in g2t_run.json when the run is still marked "running" (it stopped early)."""
    f = out_root / "g2t_run.json"
    try:
        prov = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return
    if prov.get("status") == "running":
        prov["status"], prov["error"] = status, error
        prov["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        _write_run_record(out_root, prov)


def provenance(params: dict[str, Any]) -> dict[str, Any]:
    """Versions and settings of a run, written to ``g2t_run.json`` so a matrix can be reproduced."""
    from g2t import RELEASE, __version__

    versions: dict[str, str | None] = {"g2t": __version__, "python": platform.python_version()}
    for mod, name in (("Bio", "biopython"), ("pandas", "pandas"), ("ete3", "ete3"), ("yaml", "pyyaml")):
        try:
            versions[name] = importlib.import_module(mod).__version__
        except Exception:  # not installed, or (ete3 on Python 3.13) not importable
            versions[name] = None
    return {
        "release": RELEASE,
        "date": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "command": redact_argv(sys.argv),
        "platform": platform.platform(),
        "versions": versions,
        "parameters": params,
    }


def run(*args: Any, **kwargs: Any) -> PipelineResult:
    """Run the full g2t pipeline (see ``_run``); an exception or Ctrl-C marks g2t_run.json as not finished."""
    import inspect

    out = inspect.signature(_run).bind(*args, **kwargs).arguments["output_dir"]
    try:
        return _run(*args, **kwargs)
    except KeyboardInterrupt:
        _mark_run(Path(out).expanduser().resolve(), "interrupted")
        raise
    except BaseException as e:
        _mark_run(Path(out).expanduser().resolve(), "failed", f"{type(e).__name__}: {e}")
        raise


def _run(
    input_files: list[str],
    output_dir: str,
    stream: bool = True,
    batch: bool = False,
    max_tasks: int = 1,
    resume: bool = False,
    quiet: bool = False,
    skip_extract: bool = False,
    skip_classify: bool = False,
    skip_voucher: bool = False,
    skip_organize: bool = False,
    skip_reconcile: bool = False,
    skip_verify: bool = False,
    skip_screen: bool = False,
    reconcile_min_confidence: str = "medium",
    normalize_columns: bool = False,
    extract_extra: dict | None = None,
    classify_extra: dict | None = None,
    voucher_extra: dict | None = None,
    organize_extra: dict | None = None,
) -> PipelineResult:
    """Run the full g2t pipeline: extract -> classify -> voucher -> reconcile -> organize.

    The reconcile step (3b) merges specimen groups whose vouchers are written
    differently (e.g. COI_ZMMU_WS399 / 28S_ZMMU_WS399 / WS399) when the GenBank
    records give evidence (shared paper, date, coordinates); see g2t.reconcile.
    Set skip_reconcile=True to organize the exact-match vouchers instead.

    Step 2b (default) checks the rRNA records against their sequence (g2t.verify: profile HMMs of
    12S, 16S, 18S, 5.8S, 28S) and uses the sequence's gene types where they differ from the
    annotation; skip_verify=True keeps the annotation's types (the behaviour before v0.05).
    Step 5 (default) flags possible contaminated / misidentified sequences per marker (g2t.screen):
    organized_genes/screen.csv and a screen_flags column in the matrix; skip_screen=True skips it.

    Returns a PipelineResult with status and output paths.
    """
    start_time = time.monotonic()
    run_params = {k: v for k, v in locals().items() if k != "start_time"}
    log_lines: list[str] = []
    steps_completed = 0

    out_root = Path(output_dir).expanduser().resolve()
    out_root.mkdir(parents=True, exist_ok=True)

    extract_dir = out_root / "gb_metadata"
    classify_dir = out_root / "labeled_genes"
    voucher_dir = out_root / "updated_species_vouchers"
    organize_dir = out_root / "organized_genes"

    for d in (extract_dir, classify_dir, voucher_dir, organize_dir):
        d.mkdir(parents=True, exist_ok=True)

    out_final_csv = extract_dir / "final.csv"
    out_assigned_all = classify_dir / "assigned_genes_types_all.csv"
    out_updated_voucher = voucher_dir / "updated_species_voucher.csv"
    out_reconciled = voucher_dir / "reconciled_species_voucher.csv"
    out_organized = organize_dir / "organized_species_voucher.csv"

    # the record exists from the first second: a crash or Ctrl-C leaves status "running"/"failed", not nothing
    from g2t.extract import discover_gb_files

    gb_files, _, _ = discover_gb_files([p for p in input_files if Path(p).exists()])
    gb_inputs = [(Path(f), True) for f in gb_files]  # raw inputs: size + mtime, not a full hash
    manifest = StepManifest(out_root / ".g2t_steps.json")
    prov = provenance(run_params)
    prov["inputs"] = [
        {"path": str(Path(f).resolve()), "bytes": Path(f).stat().st_size, "sha256": _sha256(f)} for f in gb_files
    ]
    prov["taxonomy_source"] = (
        "ete3 local NCBI taxonomy database"
        if prov["versions"].get("ete3")
        else "NCBI Taxonomy via Entrez, cached in gb_metadata/taxonomy_cache.json (empty without network)"
    )
    prov["status"] = "running"
    _write_run_record(out_root, prov)

    def _fail(msg: str) -> PipelineResult:
        _mark_run(out_root, "failed", msg)
        return PipelineResult(
            success=False,
            output_dir=str(out_root),
            steps_completed=steps_completed,
            elapsed=time.monotonic() - start_time,
            log=log_lines + [msg],
        )

    # --- Step 1: Extract ---
    step1_kwargs = dict(
        input_files=input_files,
        output_dir=str(extract_dir),
        stream=stream,
        batch=batch,
        max_tasks=max_tasks,
        final_name="final.csv",
    )
    if extract_extra:
        step1_kwargs.update(extract_extra)
    err = _run_step(
        step_num=1,
        skip=skip_extract,
        resume=resume,
        output_path=out_final_csv,
        module_path="g2t.extract",
        func_name="extract",
        kwargs=step1_kwargs,
        quiet=quiet,
        log_lines=log_lines,
        fallback_dir=extract_dir,
        fallback_glob="*final*.csv",
        manifest=manifest,
        inputs=gb_inputs,
    )
    if err:
        return _fail(err)
    if not skip_extract:
        steps_completed += 1

    # --- Step 2: Classify ---
    step2_kwargs = dict(
        input_file=str(out_final_csv),
        output_dir=str(classify_dir),
    )
    if classify_extra:
        step2_kwargs.update(classify_extra)
    err = _run_step(
        step_num=2,
        skip=skip_classify,
        resume=resume,
        output_path=out_assigned_all,
        module_path="g2t.classify",
        func_name="classify",
        kwargs=step2_kwargs,
        quiet=quiet,
        log_lines=log_lines,
        fallback_dir=classify_dir,
        fallback_glob="*assigned*all*.csv",
        manifest=manifest,
        inputs=[(out_final_csv, False)],
    )
    if err:
        return _fail(err)
    if not skip_classify:
        steps_completed += 1

    # --- Step 2b: rRNA types from the sequence (default) ---
    if not skip_verify:
        from g2t.extract import discover_gb_files as _gb
        from g2t.verify import pipeline_step

        logger.info("Step 2b: checking rRNA gene types against the sequences (g2t-verify)")
        try:
            gbs, _, _ = _gb([p for p in input_files if Path(p).exists()])
            lines = pipeline_step([str(f) for f in gbs], out_root)
        except (Exception, SystemExit) as e:  # noqa: BLE001 - a failed check must not lose the annotation result
            lines = [f"Step 2b failed ({type(e).__name__}: {e}); rRNA types from the annotation"]
        log_lines.extend(lines)
        for line in lines:
            logger.info("  " + line)
    else:
        # a --no-verify (re)run after a run with verify: the tables still hold verify's changes
        from g2t.verify import restore_annotation

        back = restore_annotation(out_root / "labeled_genes")
        if back:
            msg = "--no-verify: restored the annotation-only tables of a previous verify run: " + ", ".join(back)
            log_lines.append(msg)
            logger.info(msg)

    if not skip_classify and is_valid_output(out_assigned_all):
        # step 2b rewrites the table: the entry must describe the table the later steps read
        manifest.record(2, out_assigned_all, [(out_final_csv, False)])

    # --resume must not reuse 3/3b/4 outputs made with other settings (step 2b rewrites the
    # assigned table, so switching --no-verify on/off invalidates the voucher table too)
    params_file = out_root / ".g2t_params.json"
    # also: every setting of steps 3/3b/4/5 and the hash of the assigned table (a re-run step 1/2/2b that
    # changed it must invalidate the later steps; A-009)
    params = json.loads(
        json.dumps(
            {
                "skip_reconcile": bool(skip_reconcile),
                "reconcile_min_confidence": reconcile_min_confidence,
                "skip_verify": bool(skip_verify),
                "skip_screen": bool(skip_screen),
                "normalize_columns": bool(normalize_columns),
                "voucher_extra": voucher_extra or {},
                "organize_extra": organize_extra or {},
                "assigned_sha256": _sha256(str(out_assigned_all)) if Path(out_assigned_all).exists() else None,
            },
            default=str,
            sort_keys=True,
        )
    )
    try:
        old_params = json.loads(params_file.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        old_params = None
    resume_late = resume and old_params == params
    if resume and not resume_late:
        msg = "Reconcile settings changed (or unknown) since the last run: re-running steps 3, 3b and 4"
        log_lines.append(msg)
        logger.info(msg)

    # --- Step 3: Voucher ---
    step3_kwargs: dict[str, Any] = dict(
        file_path=str(out_assigned_all),
        output_dir=str(voucher_dir),
    )
    if normalize_columns:
        step3_kwargs["normalize_column_names"] = True
    if voucher_extra:
        step3_kwargs.update(voucher_extra)
    err = _run_step(
        step_num=3,
        skip=skip_voucher,
        resume=resume_late,
        output_path=out_updated_voucher,
        module_path="g2t.voucher",
        func_name="build_species_vouchers",
        kwargs=step3_kwargs,
        quiet=quiet,
        log_lines=log_lines,
        fallback_dir=voucher_dir,
        fallback_glob="updated_species_voucher*.csv",
        manifest=manifest,
        inputs=[(out_assigned_all, False)],
    )
    if err:
        return _fail(err)
    if not skip_voucher:
        steps_completed += 1

    # --- Step 3b: Reconcile voucher variants ---
    organize_input = out_updated_voucher
    if not skip_reconcile:
        from g2t.reconcile import ReconcileConfig

        err = _run_step(
            step_num="3b",
            skip=False,
            resume=resume_late,
            output_path=out_reconciled,
            module_path="g2t.reconcile",
            func_name="reconcile",
            kwargs=dict(
                input_file=str(out_updated_voucher),
                output_dir=str(voucher_dir),
                config=ReconcileConfig(min_confidence=reconcile_min_confidence),
            ),
            quiet=quiet,
            log_lines=log_lines,
            manifest=manifest,
            inputs=[(out_updated_voucher, False)],
        )
        if err:
            return _fail(err)
        organize_input = out_reconciled
        steps_completed += 1

    # --- Step 4: Organize ---
    step4_kwargs = dict(
        input_file=str(organize_input),
        output_file=str(out_organized),
    )
    if organize_extra:
        step4_kwargs.update(organize_extra)
    err = _run_step(
        step_num=4,
        skip=skip_organize,
        resume=resume_late,
        output_path=out_organized,
        module_path="g2t.organize",
        func_name="organize",
        kwargs=step4_kwargs,
        quiet=quiet,
        log_lines=log_lines,
        manifest=manifest,
        inputs=[(organize_input, False)],
    )
    if err:
        return _fail(err)
    if not skip_organize:
        steps_completed += 1
        # only now: a run that stopped before step 4 must not make the old matrix look current (A-009)
        params_file.write_text(json.dumps(params), encoding="utf-8")

    # --- Step 5: contamination / misidentification screen (default) ---
    if not skip_screen and out_organized.exists():
        from g2t.extract import discover_gb_files as _gb5
        from g2t.screen import pipeline_step as screen_step

        logger.info("Step 5: screening for contaminated / misidentified sequences (g2t-screen)")
        try:
            gbs5, _, _ = _gb5([p for p in input_files if Path(p).exists()])
            lines5 = screen_step([str(f) for f in gbs5], out_root)
            steps_completed += 1
        except (Exception, SystemExit) as e:  # noqa: BLE001 - the matrix is already written
            lines5 = [f"Step 5 failed ({type(e).__name__}: {e}); matrix written without screen flags"]
        log_lines.extend(lines5)
        for line in lines5:
            logger.info("  " + line)
        if not skip_organize and is_valid_output(out_organized):
            # step 5 adds screen_flags to the matrix: the entry must describe the final matrix
            manifest.record(4, out_organized, [(organize_input, False)])

    elapsed = time.monotonic() - start_time
    prov["steps_completed"], prov["elapsed_s"] = steps_completed, round(elapsed, 1)
    prov["status"], prov["error"] = "success", None
    prov["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    _write_run_record(out_root, prov)
    return PipelineResult(
        success=True,
        output_dir=str(out_root),
        steps_completed=steps_completed,
        final_output=str(out_organized),
        elapsed=elapsed,
        log=log_lines,
    )


def _find_fallback(directory: Path, pattern: str, target: Path, step_name: str):
    """Raise when the expected output is missing; name a look-alike file when one exists.

    The next step reads ``target`` by its fixed name, so a look-alike cannot be used in its place.
    """
    if is_valid_output(target):
        return
    candidates = sorted(directory.glob(pattern), key=lambda p: p.stat().st_mtime, reverse=True)
    hint = f" (found {candidates[0].name}; rename it to {target.name})" if candidates else ""
    raise FileNotFoundError(f"{step_name}: no valid output at {target}{hint}")

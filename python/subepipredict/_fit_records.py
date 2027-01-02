"""Commit and verify a single area's ranking and all its bootstrapped members.

Only the completion record authorizes reuse. The snapshot at the origin is
deliberately separate from later observations used to verify the forecast.
"""

from __future__ import annotations

import hashlib
import io
import os
from pathlib import Path
from uuid import uuid4

import numpy as np

from .errors import SubEpiPredictError
from .io import from_json, load_mat, save_mat, to_json
from .search import unique_rows_stable
from .settings import FIT_REVISION, subepidemicFitSignature
from .utils import Struct, data_file_name, is_example_dir, load_matrix, resolve_input_file


def _marker(names):
    screen = Path(names.abc_mat())
    return screen.with_name("complete-" + screen.name[len("ABC-"):])


def _fingerprint(names, opts, column):
    # The first difference needs the preceding cumulative total. Keep the
    # original offset even when leading zeros will be removed.
    width = int(opts.calibrationperiod1) + int(opts.cumulative1)
    key = (names.cadfilename2, int(opts.DT), int(opts.cumulative1),
           np.asarray(opts.datevecfirst1, dtype=int).ravel().tolist(),
           int(opts.calibrationperiod1), len(column))
    digest = hashlib.sha256(to_json(key).encode("utf-8"))
    digest.update(np.asarray(column[-width:], dtype="<f8").tobytes())
    return digest.hexdigest()


def begin_fit(names, opts, column):
    """Invalidate any earlier completion even if the new attempt is skipped."""
    _marker(names).unlink(missing_ok=True)
    return Struct(fitRunId=uuid4().hex, calibrationFingerprint=_fingerprint(names, opts, column))


def _require(ok, message):
    if not ok:
        raise SubEpiPredictError("SubEpiPredict:IncompleteFit", message + ". Run the fit again.")


def _members(names, count):
    yield 0, Path(names.abc_mat())
    for rank in range(1, count + 1):
        yield rank, Path(names.ranked_mat(rank))


def complete_fit(names, identity, count, requested, opts, signature, data):
    """Reopen each saved file, verify the run and ranking, then publish atomically."""
    digests = {}
    for rank, path in _members(names, count):
        # Hash the very bytes checked here. Reuse can then detect changes
        # without repeatedly decompressing large bootstrap arrays.
        raw = path.read_bytes()
        item = load_mat(io.BytesIO(raw))
        _require(all(item.get(k) == v for k, v in identity.items()), "Wrong run in " + path.name)
        _require(np.array_equal(item.data1, data, equal_nan=True), "Wrong data in " + path.name)
        if rank == 0:
            ranking = item.RMSES
            ranked, _ = unique_rows_stable(ranking)
            _require(1 <= count <= min(requested, len(ranked)), "Invalid number of ranked models")
        else:
            n, threshold, score = ranked[rank - 1]
            _require(item.rank1.item() == rank and item.topmodelsx.item() == count
                     and item.topmodelsRequested.item() == requested
                     and item.M.item() == opts.B and item.numstartpoints.item() == opts.numstartpoints
                     and item.fitSignatureJSON == signature and item.npatches.item() == n
                     and item.Phatss.shape == (opts.B, 4 * n + 2) and item.onset_thr.item() == threshold
                     and np.array_equal(item.RMSESx, ranking, equal_nan=True)
                     and item.AICc_best.item() == score,
                     "Inconsistent ranked fit in " + path.name)
        digests[path.name] = hashlib.sha256(raw).hexdigest()
        del raw, item
    marker = _marker(names)
    temp = marker.with_name("." + identity.fitRunId + ".mat")
    try:
        save_mat(str(temp), dict(**identity, topmodelsx=count, topmodelsRequested=requested,
                                 M=opts.B, numstartpoints=opts.numstartpoints, fitSignatureJSON=signature,
                                 memberDigestsJSON=to_json(digests), recordVersion=1))
        os.replace(temp, marker)
    finally:
        temp.unlink(missing_ok=True)


def _file_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verified_screen(screen, input_dir, expected_run):
    """Verify a driver-generated ABC file when only its path is available."""
    screen = Path(screen)
    _require(screen.name.startswith("ABC-"), "Invalid saved screen filename")
    stem = screen.stem[len("ABC-"):]
    names = Struct(
        cadfilename2=screen.name,
        abc_mat=lambda: screen,
        ranked_mat=lambda k: screen.with_name(f"modifiedLogisticPatch-{stem}-rank-{k}.mat"),
    )
    return verified_fit(names, None, input_dir, expected_run=expected_run)


def verified_fit(names, opts, input_dir, *, settings=None, expected_run=None):
    """Check the snapshot and every member, including ranks beyond a plotted subset.

    Rolling reuse also checks the original fit settings. Direct reports
    may use another forecast seed or rank subset. With no caller options
    (standalone helpers), recover the input identity from verified rank 1.
    """
    marker = _marker(names)
    _require(marker.is_file(), "Missing completion record for " + names.cadfilename2)
    try:
        record = load_mat(str(marker))
        count = int(record.topmodelsx.item())
        digests = from_json(record.memberDigestsJSON)
        _require(record.recordVersion.item() == 1 and isinstance(record.fitRunId, str)
                 and len(record.fitRunId) == 32 and count == record.topmodelsx.item()
                 and 1 <= count <= record.topmodelsRequested.item() and len(digests) == count + 1,
                 "Invalid completion record")
        signature = from_json(record.fitSignatureJSON)
        _require(signature.get("fitRevision") == FIT_REVISION and isinstance(signature.get("settings"), dict),
                 "Outdated or missing fit signature")
        if expected_run is not None:
            _require(record.fitRunId == expected_run, "The fit changed before reporting")
        if settings is not None:
            requested = 1 if opts.npatches_fixed == 1 else opts.topmodelsx
            _require(record.M.item() == opts.B and record.numstartpoints.item() == opts.numstartpoints
                     and record.topmodelsRequested.item() == requested, "Fit options changed")
            same, changes = subepidemicFitSignature(signature, settings, compare=True)
            _require(same, "Fit settings changed: " + ", ".join(changes))
        # The completion record must still describe the saved run, even
        # if the record itself was edited or only partly restored.
        first = load_mat(names.ranked_mat(1))
        for field in ("fitRunId", "calibrationFingerprint", "M", "numstartpoints",
                      "topmodelsx", "topmodelsRequested", "fitSignatureJSON"):
            _require(np.array_equal(first[field], record[field]), "Completion record mismatch for " + field)
        for _, path in _members(names, count):
            _require(digests.get(path.name) == _file_digest(path), "Changed fit file " + path.name)
        if opts is None:
            opts = Struct(DT=first.DT.item(), datevecfirst1=first.datevecfirst1,
                          cumulative1=first.cumulative1.item(), calibrationperiod1=first.calibrationperiod1.item())
            names = Struct(cadfilename2=first.datafilename2[:-4], outbreakx=first.outbreak1.item(),
                           cadtemporal=first.cadtemporal, caddisease=first.caddisease, datatype=first.datatype,
                           cadregion=first.cadregion, caddate1=first.caddate1)
        filename = data_file_name(opts.cumulative1, names.cadtemporal, names.caddisease,
                                  names.datatype, names.cadregion, names.caddate1)
        try:
            datapath = resolve_input_file(filename, input_dir)
        except FileNotFoundError as exc:
            raise SubEpiPredictError(
                "SubEpiPredict:IncompleteFit",
                f"Missing calibration snapshot {filename}. Restore it or set input_dir to its folder.",
            ) from exc
        # The user's calibration file may be a byte-for-byte copy of an
        # example. Matching history alone does not authorize example targets.
        if first.get("inputSource") == "local" and is_example_dir(os.path.dirname(datapath)):
            raise SubEpiPredictError(
                "SubEpiPredict:IncompleteFit",
                "This fit used local data. Set input_dir to the original local snapshot folder.",
            )
        source = load_matrix(datapath)
        column = source[:, int(names.outbreakx) - 1]
        _require(record.calibrationFingerprint == _fingerprint(names, opts, column),
                 "Calibration data or calendar changed")
        return Struct(runId=record.fitRunId, count=count, calibrationFingerprint=record.calibrationFingerprint)
    except SubEpiPredictError:
        raise
    except Exception as exc:
        # SciPy reports corrupt MAT data with several exception types,
        # including low-level decompressor errors and IndexError.
        raise SubEpiPredictError("SubEpiPredict:IncompleteFit",
                                 f"Cannot verify {names.cadfilename2} ({exc}). Run the fit again.") from exc

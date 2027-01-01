"""Keep one immutable set of driver outputs per invocation.

The flat output directory is a compatibility view. Read complete archives
by their manifest, never by globbing across multiple experiments.
"""

from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import tempfile

from .io import to_json
from .settings import FIT_REVISION


class RunExport:
    """A fit owns its reports. Multiple forecasts of one fit have distinct paths."""

    def __init__(self, root, kind, run_id=""):
        self.root = Path(root)
        self.kind = kind
        self.run_id = run_id
        if run_id and not re.fullmatch(r"[A-Za-z0-9_-]+", run_id):
            raise ValueError("Invalid fit run ID")
        parent = self.root / "runs" / run_id
        parent.mkdir(parents=True, exist_ok=True)
        if kind == "fit":
            self.folder = parent / "fit"
            self.folder.mkdir()  # never merge with an existing fit
        else:
            self.folder = Path(tempfile.mkdtemp(prefix=kind + "-", dir=parent))

    def publish(self, *, mirror=True, retire=(), **details):
        """Mark a complete set before refreshing its flat compatibility copies."""
        files = sorted(p for p in self.folder.iterdir() if p.is_file())
        manifest = dict(kind=self.kind, fitRunId=self.run_id, fitRevision=FIT_REVISION,
                        files=[p.name for p in files], **details)
        temp = self.folder / ".manifest.tmp"
        temp.write_text(to_json(manifest) + "\n", encoding="utf-8")
        os.replace(temp, self.folder / "manifest.json")
        if mirror:
            for source in files:
                # Readers should never see half of a CSV while it is copied.
                with tempfile.NamedTemporaryFile(dir=self.root, delete=False) as tmp:
                    target = Path(tmp.name)
                try:
                    shutil.copyfile(source, target)
                    os.replace(target, self.root / source.name)
                finally:
                    target.unlink(missing_ok=True)
        # An unscored run cannot leave a scored table beside its trajectories.
        # Save even a pre-m13 copy before retiring it from the flat view.
        retired = None
        for filename in retire:
            source = self.root / Path(filename).name
            if source.is_file():
                if retired is None:
                    retired = Path(tempfile.mkdtemp(prefix="superseded-", dir=self.root / "runs"))
                source.rename(retired / source.name)
        return str(self.folder)


def archive_fit(names, identity, members, marker, options, signature, source, actual_rows):
    """Copy exactly the committed ranks, the screen and its generated companions."""
    archive = RunExport(names.output_dir, "fit", identity.fitRunId)
    screen = Path(names.abc_mat())
    for path in members:
        shutil.copyfile(path, archive.folder / Path(path).name)
    for tail in ("-refinementProfile.csv", "-refinementSummary.csv", "-thresholdSensitivity.png"):
        companion = screen.with_name(screen.stem + tail)
        if companion.is_file():
            shutil.copyfile(companion, archive.folder / companion.name)
    shutil.copyfile(marker, archive.folder / marker.name)
    return archive.publish(mirror=False, area=names.outbreakx, origin=names.caddate1, source=source,
                           calibrationperiod1=names.calibrationperiod1, actualRows=actual_rows,
                           options=vars(options), fitSignature=signature,
                           calibrationFingerprint=identity.calibrationFingerprint)

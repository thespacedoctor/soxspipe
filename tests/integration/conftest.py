"""Fixtures shared by the integration tests of the data organiser."""

from __future__ import annotations

import os

import pytest

from tests.conftest import RecordingLogger
from tests.factories import calibration_chain_frames, insert_frames, workspace_organiser
from tests.factories.workspaces import WorkspaceTemplates, frames_digest, stub_prepare_inputs, thaw_workspace


@pytest.fixture(scope="session")
def workspace_templates(tmp_path_factory):
    """Cache the prepared workspaces that the data organiser tests copy, so each distinct one is built once (DY-2632).

    Every test that asks for a workspace gets its own copy. A template is read-only: change the copy.
    """
    baseTemp = tmp_path_factory.getbasetemp()
    # THE WORKERS OF ONE XDIST RUN SHARE THE FOLDER ABOVE THEIR OWN, SO THEY BUILD EACH TEMPLATE ONCE BETWEEN THEM
    sharedTemp = baseTemp.parent if "PYTEST_XDIST_WORKER" in os.environ else baseTemp
    folder = sharedTemp / "workspace_templates"
    folder.mkdir(exist_ok=True)
    return WorkspaceTemplates(folder, logFactory=RecordingLogger)


def _build_workspace_with_frames(scratch, log, patch, allFrames):
    """Build the two-session workspace of ``allFrames`` in ``scratch`` and run `prep` once."""
    patch.setenv("HOME", str(scratch / "home"))
    organiser = workspace_organiser(scratch, log=log)
    connection, _ = organiser._get_or_create_db_connection()
    organiser.conn = connection
    for frames in allFrames:
        insert_frames(connection, frames)
    organiser.session_create("archive")
    organiser.session_create("science")
    stub_prepare_inputs(organiser, patch)
    organiser.prepare(report=False)
    return organiser


@pytest.fixture
def workspace_with_frames(tmp_path, log, monkeypatch, workspace_templates):
    """Return a prepared two-session workspace: the calibration chain, the flat exposures given, and any extra frames.

    Call the returned function as `build(flatFrames, extraFrames=())`. Each frame table in ``extraFrames`` is
    inserted before the sessions are created and `prep` first runs. The workspace is a copy of a template that is
    built once for each distinct set of frames.
    """
    organisers = []

    def build(flatFrames, extraFrames=()):
        allFrames = (calibration_chain_frames(), flatFrames, *extraFrames)
        template = workspace_templates.get(
            ("workspace_with_frames", frames_digest(*allFrames)),
            lambda scratch, templateLog, patch: _build_workspace_with_frames(scratch, templateLog, patch, allFrames),
        )
        monkeypatch.setenv("HOME", str(tmp_path / "home"))
        organiser = thaw_workspace(template, tmp_path, log=log)
        stub_prepare_inputs(organiser, monkeypatch)
        organisers.append(organiser)
        return organiser

    yield build
    for organiser in organisers:
        if getattr(organiser, "conn", None) is not None:
            organiser.conn.close()

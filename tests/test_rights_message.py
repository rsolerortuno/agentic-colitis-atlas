"""B15: the licence message of the Block 12 rights audit follows the files of the ccRCC checkout instead of saying that there is none."""
from ucatlas.block12 import rights_release_m57 as R


def test_the_licence_message_follows_the_files_of_the_checkout(tmp_path, monkeypatch):
    (tmp_path / "README.md").write_text("MIT", encoding="utf-8")
    monkeypatch.setattr(R, "CCRCC_WORKTREE", tmp_path)
    monkeypatch.setattr(R, "_git_sha", lambda repo: "0" * 40)
    assert R.audit_licences_and_rights()["ccrcc_repo"]["author_action_required"].startswith("No LICENSE file found")
    (tmp_path / "LICENSE").write_text("MIT", encoding="utf-8")
    assert R.audit_licences_and_rights()["ccrcc_repo"]["author_action_required"].startswith("none: the ccRCC checkout has a LICENSE")

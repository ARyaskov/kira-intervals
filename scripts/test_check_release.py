"""Regression tests for release identity and immutable registry versions."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import check_release as release


def entry(version="0.1.0", **fields):
    row = dict(name=release.NAME, vers=version, yanked=False, cksum=hashlib.sha256(b"crate").hexdigest())
    return json.dumps(row | fields).encode()


class ReleaseTests(unittest.TestCase):
    def test_only_exact_manifest_tags_are_valid(self):
        package = {"name": release.NAME, "version": "0.1.0"}
        for tag in ("0.1.0", "v0.1.0"):
            self.assertEqual(release.release_version(package, tag), "0.1.0")
        for tag in ("v0.1.1", "0.1", "v0.1.0-dev", "v0.1.0\n"):
            with self.assertRaises(ValueError):
                release.release_version(package, tag)
        with self.assertRaises(ValueError):
            release.release_version(package | {"name": "another-crate"}, "v0.1.0")

    @patch("check_release.git")
    def test_lightweight_and_annotated_tags(self, git):
        ref = "refs/tags/v0.1.0"
        for refs in (f"abc\t{ref}", f"def\t{ref}\nabc\t{ref}^{{}}"):
            git.side_effect = [refs, "abc", "abc", ""]
            release.check_tag("v0.1.0", "abc")

    @patch("check_release.git")
    def test_moved_tag_wrong_event_and_dirty_tree_are_rejected(self, git):
        for remote, event, dirty in (("def", "abc", ""), ("abc", "def", ""), ("abc", "abc", " M Cargo.toml")):
            git.side_effect = [f"{remote}\trefs/tags/0.1.0", "abc", event, dirty]
            with self.assertRaises(ValueError):
                release.check_tag("0.1.0", event)

    @patch("check_release.subprocess.check_output")
    def test_only_a_successful_registry_response_is_accepted(self, run):
        for status in (b"404", b"403", b"500"):
            run.return_value = b"error\n" + status
            with self.assertRaises(ValueError):
                release.fetch_index()
        run.return_value = entry() + b"\n200"
        self.assertEqual(release.fetch_index(), entry())

    def test_invalid_or_yanked_index_never_authorizes_upload(self):
        for index in (b"", b"{", entry(yanked=True), entry(name="other"), entry(cksum=""),
                      entry(yanked=0), entry() + b"\n" + entry()):
            with self.assertRaises(ValueError):
                release.registry_checksum(index, "0.1.0")

    @patch("check_release.fetch_index")
    def test_duplicate_events_require_the_same_archive(self, fetch):
        with tempfile.TemporaryDirectory() as temp:
            file = Path(temp) / "sample.crate"
            file.write_bytes(b"crate")
            with self.assertRaises(ValueError):
                release.archive_digest(file, "b" * 64)
            fetch.return_value = entry("0.0.1")
            self.assertFalse(release.is_published("0.1.0", release.archive_digest(file)))
            fetch.return_value += b"\n" + entry()
            self.assertTrue(release.is_published("0.1.0", release.archive_digest(file)))
            file.write_bytes(b"different")
            with self.assertRaises(ValueError):
                release.is_published("0.1.0", release.archive_digest(file))

    @patch("check_release.time.sleep")
    @patch("check_release.fetch_index")
    def test_post_publish_verification_waits_for_visibility_and_times_out(self, fetch, sleep):
        with tempfile.TemporaryDirectory() as temp:
            file = Path(temp) / "sample.crate"
            file.write_bytes(b"crate")
            fetch.side_effect = [entry("0.0.1"), entry()]
            self.assertTrue(release.is_published("0.1.0", release.archive_digest(file), wait=True))
            sleep.assert_called_once()
            fetch.side_effect = None
            fetch.return_value = entry("0.0.1")
            with self.assertRaises(ValueError):
                release.is_published("0.1.0", release.archive_digest(file), wait=True)

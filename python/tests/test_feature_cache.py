"""Unit tests for FeatureMatcher.extract() LRU cache and create_matcher validation."""

import argparse
import unittest

from benchmark.common import FeatureMatcher


class _StubMatcher(FeatureMatcher):
    """Minimal concrete subclass that counts _extract calls."""
    supported_features = set()

    def __init__(self):
        super().__init__()
        self.extract_count = 0

    def _extract(self, path):
        self.extract_count += 1
        return {"path": path}

    def _match_features(self, features1, features2):
        raise NotImplementedError


class TestFeatureCache(unittest.TestCase):
    def setUp(self):
        self.m = _StubMatcher()

    def test_cache_hit(self):
        self.m.extract("a")
        self.m.extract("a")
        self.assertEqual(self.m.extract_count, 1)

    def test_two_entries_fit(self):
        self.m.extract("a")
        self.m.extract("b")
        self.m.extract("a")
        self.m.extract("b")
        self.assertEqual(self.m.extract_count, 2)

    def test_evicts_lru(self):
        self.m.extract("a")
        self.m.extract("b")
        self.m.extract("c")  # evicts "a" (least recently used)
        self.assertEqual(self.m.extract_count, 3)
        # "b" should still be cached
        self.m.extract("b")
        self.assertEqual(self.m.extract_count, 3)
        # "a" was evicted
        self.m.extract("a")
        self.assertEqual(self.m.extract_count, 4)

    def test_access_refreshes_lru_order(self):
        """Simulates the HPatches pattern: anchor image 1 is accessed, then partner rotates."""
        self.m.extract("img1")  # anchor
        self.m.extract("img2")  # partner
        self.m.extract("img1")  # re-access anchor -> moves to end
        # Now img2 is LRU; inserting img3 should evict img2, not img1
        self.m.extract("img3")
        self.assertEqual(self.m.extract_count, 3)
        # anchor still cached
        self.m.extract("img1")
        self.assertEqual(self.m.extract_count, 3)
        # img2 was evicted
        self.m.extract("img2")
        self.assertEqual(self.m.extract_count, 4)

    def test_hpatches_sequence_pattern(self):
        """Full HPatches sequence: 1 anchor + 5 partners = 6 extractions, not 10."""
        anchor = "seq/1.ppm"
        partners = [f"seq/{i}.ppm" for i in range(2, 7)]
        for partner in partners:
            self.m.extract(anchor)
            self.m.extract(partner)
        # anchor extracted once + 5 partners = 6
        self.assertEqual(self.m.extract_count, 6)


class TestCreateMatcher(unittest.TestCase):
    """Validation in create_matcher()."""

    @staticmethod
    def _args(**kwargs):
        defaults = dict(features="sift", matcher="bfmatcher", num_features=None,
                        lowe_ratio=None, resize=None)
        defaults.update(kwargs)
        return argparse.Namespace(**defaults)

    def test_end_to_end_matcher_rejects_lightglue(self):
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmark"))
        from features import create_matcher  # noqa: E402
        with self.assertRaises(ValueError, msg="LoMa should reject --matcher lightglue"):
            create_matcher(self._args(features="loma", matcher="lightglue"))

    def test_end_to_end_matcher_accepts_default(self):
        """LoMa with default matcher (bfmatcher) should not raise on validation;
        it may fail later on import, but the check itself should pass."""
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmark"))
        from features import create_matcher  # noqa: E402
        try:
            create_matcher(self._args(features="loma", matcher="bfmatcher"))
        except ValueError:
            self.fail("LoMa with default matcher should not raise ValueError")
        except (ImportError, ModuleNotFoundError):
            pass  # LoMa not installed, but validation passed


if __name__ == "__main__":
    unittest.main()

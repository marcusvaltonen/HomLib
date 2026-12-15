"""HPatches: download, the image pairs, and the matches files of hpatches_features.py."""

import sys
from pathlib import Path

import numpy as np

# common.py is in the parent directory (benchmark/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import corr_orientations  # noqa: E402

HPATCHES_URL = "http://icvl.ee.ic.ac.uk/vgg/hpatches/sequences/hpatches-sequences-release.tar.gz"
HPATCHES_DIRNAME = "hpatches-sequences-release"


def download_hpatches(data_dir: Path) -> Path:
    """Download and extract HPatches if not already present."""
    seq_dir = data_dir / HPATCHES_DIRNAME
    if seq_dir.exists():
        return seq_dir
    import tarfile
    import tempfile
    import urllib.request
    archive = data_dir / "hpatches-sequences-release.tar.gz"
    if not archive.exists():
        print(f"Downloading HPatches to {archive} ...")
        data_dir.mkdir(parents=True, exist_ok=True)
        part = archive.with_name(archive.name + ".part")
        urllib.request.urlretrieve(HPATCHES_URL, part)
        part.replace(archive)   # an interrupted download leaves only the .part file
    print("Extracting ...")
    # Into a temporary directory, renamed when complete: an interrupted extraction isn't reused
    with tempfile.TemporaryDirectory(dir=data_dir) as tmp, tarfile.open(archive, "r:gz") as tar:
        if hasattr(tarfile, "data_filter"):
            tar.extractall(tmp, filter="data")
        else:
            # Pythons without extraction filters (before 3.10.12): check the members ourselves
            for m in tar.getmembers():
                if Path(m.name).is_absolute() or ".." in Path(m.name).parts or not (m.isfile() or m.isdir()):
                    raise RuntimeError(f"{archive}: unexpected member {m.name}")
            tar.extractall(tmp)
        (Path(tmp) / HPATCHES_DIRNAME).replace(seq_dir)
    return seq_dir


def load_hpatches_pairs(seq_dir: Path, max_sequences: int | None = None):
    """The list of (sequence name, image index i, path of image 1, path of image i, H from image 1 to
    image i). Warns if the full dataset doesn't have its 116 sequences and 580 pairs."""
    sequences = sorted(p for p in seq_dir.iterdir() if p.is_dir())
    if max_sequences is not None:
        sequences = sequences[:max_sequences]
    pairs = []
    for seq in sequences:
        ref_path = seq / "1.ppm"
        if not ref_path.exists():
            continue
        for i in range(2, 7):
            img_path = seq / f"{i}.ppm"
            h_path = seq / f"H_1_{i}"
            if not img_path.exists() or not h_path.exists():
                continue
            H_gt = np.loadtxt(h_path).reshape(3, 3)
            pairs.append((seq.name, i, str(ref_path), str(img_path), H_gt))
    if max_sequences is None and (len(sequences), len(pairs)) != (116, 580):
        print(f"Warning: {seq_dir} has {len(sequences)} sequences and {len(pairs)} pairs, instead of "
              "116 and 580: the dataset is incomplete or modified")
    return pairs


def centering(width, height):
    """The translation that centers the points of an image of this size on its center
    ((w - 1) / 2, (h - 1) / 2, with (0, 0) at the center of the top-left pixel, as OpenCV)"""
    return np.array([[1, 0, -(width - 1) / 2], [0, 1, -(height - 1) / 2], [0, 0, 1.0]])


def save_matches(path: Path, pairs):
    """Save the matches to a .npz file. pairs maps "seq/i" to dict(corr: the matches, Nx10, in the
    layout of HEB (common.CORR_COLUMNS: the points in pixels, the SIFT angles in degrees and scales,
    or NaN for features without them, the SNN ratio or 1 - the confidence of the match, and the
    inlier labels, 1.0 within 5 px of H and 0.0 otherwise, as HEB's (common.LABEL_THRESHOLD), which
    the benchmarks don't read: they compute the true inliers with H at their threshold);
    H: the ground truth of HPatches, in pixels; width, height: of image 1; width2, height2: of image
    i)."""
    flat = {}
    for k, p in pairs.items():
        flat[k + ":corr"], flat[k + ":H"] = p["corr"], p["H"]
        flat[k + ":size"] = np.array([p["width"], p["height"]])
        flat[k + ":size2"] = np.array([p["width2"], p["height2"]])
    np.savez_compressed(path, **flat)


def save_subset(path: Path, output: Path, keys):
    """Save the matches of the pairs keys of the matches file path to output, as they are"""
    flat = np.load(path)
    missing = sorted(set(keys) - {f.rsplit(":", 1)[0] for f in flat.files})
    if missing:
        raise KeyError(f"{path} has no pair {', '.join(missing)}")
    np.savez_compressed(output, **{f: flat[f] for f in flat.files if f.rsplit(":", 1)[0] in keys})


def load_matches(path: Path):
    """The matches of a file of save_matches, or of the older files (test-data-v1), as dicts of x, y:
    2xN points centered on their image; H: the ground truth in these coordinates; scores: N scores,
    higher for a better match (1 - the SNN ratio for SIFT), or None; width, height: of image 1;
    width2, height2: of image i, or None if unknown; ori, scale: 2xN orientations (the tangent
    directions, in radians: common.corr_orientations) and scales of the keypoints, row 0 in image 1
    and row 1 in image i, or None for features without them. The inlier labels of the file aren't
    returned: the benchmarks compute the true inliers from H.

    The older files have the centered points and ground truth (":x", ":y", ":H") instead of ":corr",
    and no orientations; those written before the size of image i was saved (":size2") give None
    for width2 and height2 (add_image_sizes reads them from HPatches), and before the scores
    (":scores"), None for them."""
    flat = np.load(path)
    keys = sorted({k.rsplit(":", 1)[0] for k in flat.files})
    pairs = {}
    for k in keys:
        w1, h1 = (int(v) for v in flat[k + ":size"])
        w2, h2 = (int(v) for v in flat[k + ":size2"]) if k + ":size2" in flat.files else (None, None)
        if k + ":corr" in flat.files:
            corr = flat[k + ":corr"]
            T1, T2 = centering(w1, h1), centering(w2, h2)
            ori, scale = corr_orientations(corr)
            pairs[k] = dict(x=(corr[:, 0:2] + T1[:2, 2]).T, y=(corr[:, 2:4] + T2[:2, 2]).T,
                            H=T2 @ flat[k + ":H"] @ np.linalg.inv(T1), scores=1 - corr[:, 8], ori=ori, scale=scale)
        else:
            scores = flat[k + ":scores"] if k + ":scores" in flat.files else None
            pairs[k] = dict(x=flat[k + ":x"], y=flat[k + ":y"], H=flat[k + ":H"], scores=scores, ori=None,
                            scale=None)
        pairs[k].update(width=w1, height=h1, width2=w2, height2=h2)
    return pairs


def ppm_size(path: Path):
    """(width, height) of a PPM image (the format of HPatches), from its header."""
    with open(path, "rb") as f:
        tokens = []
        while len(tokens) < 3:   # the magic number, the width and the height
            line = f.readline()
            if not line:
                break
            tokens += line.split(b"#")[0].split()
    if len(tokens) < 3 or tokens[0] not in (b"P3", b"P6"):
        raise ValueError(f"{path} isn't a PPM image")
    return int(tokens[1]), int(tokens[2])


def add_image_sizes(pairs, seq_dir: Path):
    """Fill in the missing sizes of image i (width2, height2) of the pairs "seq/i", from the images
    of HPatches in seq_dir. Checks the size of image 1 against the matches file."""
    for k, p in pairs.items():
        if p["width2"] is not None:
            continue
        seq, i = k.split("/")
        if ppm_size(seq_dir / seq / "1.ppm") != (p["width"], p["height"]):
            raise RuntimeError(f"{k}: image 1 in {seq_dir} isn't {p['width']}x{p['height']}, as in the matches "
                               "file")
        p["width2"], p["height2"] = ppm_size(seq_dir / seq / f"{i}.ppm")

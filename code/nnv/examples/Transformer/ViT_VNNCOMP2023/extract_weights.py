"""Extract VNN-COMP 2023 ViT weights from ONNX into a .mat the NNV driver loads.

The weights come from extract_weights_one.extract_one, the same conversion as at
dispatch: ONNX-native matrices (in,out), BatchNorm folded to per-channel (scale,
shift), and any graph but the two known ones refused. This script adds the 100
inputs+labels per model and onnxruntime reference logits.

Usage:  python extract_weights.py [--benchmark-root PATH]
        The benchmark checkout (the n2v benchmarks/vit_vnncomp2023 directory,
        containing onnx/ and instances/) is located, in order, from:
          1) --benchmark-root PATH
          2) the $N2V_VIT_BENCHMARK environment variable
          3) ./vit_vnncomp2023 next to this script (vendored/symlinked checkout)
Outputs (next to this script):  pgd_2_3_16.mat, ibp_3_3_8.mat
"""
import argparse
import os
from pathlib import Path
import numpy as np
from scipy.io import savemat

from extract_weights_one import MEAN, STD, extract_one

HERE = Path(__file__).resolve().parent


def resolve_benchmark_root(cli_root=None):
    """Locate the n2v vit_vnncomp2023 benchmark checkout (see module docstring)."""
    if cli_root is not None:
        root = Path(cli_root)
    elif os.environ.get("N2V_VIT_BENCHMARK"):
        root = Path(os.environ["N2V_VIT_BENCHMARK"])
    else:
        root = HERE / "vit_vnncomp2023"
    root = root.expanduser().resolve()
    if not (root / "onnx").is_dir() or not (root / "instances").is_dir():
        raise SystemExit(
            f"benchmark root {root} is missing onnx/ or instances/. Pass "
            f"--benchmark-root PATH or set $N2V_VIT_BENCHMARK to the n2v "
            f"benchmarks/vit_vnncomp2023 checkout.")
    return root

NAMES = ("pgd_2_3_16", "ibp_3_3_8")


def extract(name, onnx_dir, npz_dir):
    out = extract_one(onnx_dir / f"{name}.onnx")
    out["name"] = name
    blocks = out["blocks"]

    # vendored inputs
    npz = np.load(npz_dir / f"{name}.npz")
    images = npz["images"].astype(np.float64)  # (100,3,32,32) in [0,1]
    out["images"] = images
    out["labels"] = npz["labels"].astype(np.float64)  # (100,)

    # onnxruntime reference logits on the first 5 NORMALISED images (parity oracle)
    import onnxruntime as ort
    sess = ort.InferenceSession(out["onnx_bytes"].tobytes(),   # the bytes the weights are from
                                providers=["CPUExecutionProvider"])
    iname = sess.get_inputs()[0].name
    norm = (images - MEAN.reshape(1, 3, 1, 1)) / STD.reshape(1, 3, 1, 1)
    ref = []
    for k in range(5):
        xin = norm[k:k+1].astype(np.float32)
        y = sess.run(None, {iname: xin})[0].reshape(-1)
        ref.append(y.astype(np.float64))
    out["ref_logits"] = np.array(ref)        # (5,10)
    out["ref_norm_images"] = norm[:5]        # (5,3,32,32) normalised

    savemat(str(HERE / f"{name}.mat"), out, do_compression=True)
    # report shapes for a sanity log
    print(f"[{name}] proj_w{out['proj_w'].shape} pos{out['pos'].shape} "
          f"Mq{blocks[0]['Mq'].shape} ff1_W{blocks[0]['ff1_W'].shape} "
          f"head_W{out['head_W'].shape} images{out['images'].shape}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Extract VNN-COMP 2023 ViT weights from ONNX into .mat files.")
    ap.add_argument("--benchmark-root", default=None,
                    help="n2v benchmarks/vit_vnncomp2023 checkout (with onnx/ and "
                         "instances/). Defaults to $N2V_VIT_BENCHMARK or "
                         "./vit_vnncomp2023 next to this script.")
    args = ap.parse_args()
    root = resolve_benchmark_root(args.benchmark_root)
    onnx_dir = root / "onnx"
    npz_dir = root / "instances"
    for nm in NAMES:
        extract(nm, onnx_dir=onnx_dir, npz_dir=npz_dir)
    print("OK")

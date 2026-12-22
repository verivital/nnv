"""Dispatch-time single-ONNX -> weights-only .mat extractor for the VNN-COMP 2023 ViT.

Same parsing contract as extract_weights.py (initializer-by-name + BatchNorm-fold to
per-channel scale/shift), except that a MatMul weight is found through the bias that is
added to its result, not through the order of the nodes. Reduced to ONE
onnx in / ONE .mat out with NO images, NO labels, NO onnxruntime oracle: the vnnlib
supplies the verification box at dispatch, so the bundle only needs the weights +
architecture scalars that ViTReach.load / ViTCrown.toOps consume.

MATLAB's importNetworkFromONNX is unusable here (opset-9 Slice-v1 + the per-token
BatchNorm transpose make the importer fuse/refuse the graph -- see ViTReach.m header
and model.py), so a protobuf-level extractor is required; this is it.

Usage (dispatch):
    python extract_weights_one.py MODEL.onnx OUT.mat
       [--mean R G B] [--std R G B]   # CIFAR-10 defaults baked in

depth and patch are read straight from the initializers (no config dict needed),
so the SAME script handles pgd_2_3_16 and ibp_3_3_8. A graph that computes anything else
from its weights is refused (see KNOWN).
"""
import argparse
import hashlib
from decimal import Decimal, localcontext

import numpy as np
import onnx
from onnx import numpy_helper
from scipy.io import savemat

# CIFAR-10 normalisation (the vnnlib box is in normalised space already in this
# benchmark, but ViTReach.epsBox/normImg keep mean/std so the .mat stays self-
# describing and a raw-[0,1] box can also be normalised MATLAB-side if needed).
MEAN = np.array([0.4914, 0.4822, 0.4465], dtype=np.float64)
STD = np.array([0.2023, 0.1994, 0.2010], dtype=np.float64)

# ViTCrown.toOps builds the network from the weights alone: heads, scaling, axes,
# epsilon and so on are assumed. These are the graphs it was checked against. A new one
# may be added after its outputs were compared with ViTCrown.evalOps.
KNOWN = {
    "3c5d34e41b2b1f779be10c382084ff68dfa2cd0ff38308fbbec3282bb6458716": "ibp_3_3_8",
    "69d6e5d1cfaa86086c4c6d4c212d9e3db9ebfe5cdbf0ba098719c8bc3df89327": "pgd_2_3_16",
}


def arr(init):
    return numpy_helper.to_array(init).astype(np.float64)


def fingerprint(proto):
    """Hash of what the graph computes, except for the values of its weights: operators,
    attributes, constants, wiring, shapes and the names of the parameters. It is taken
    from the output backwards, so the order of the nodes and the names of intermediate
    results do not matter."""
    def digest(*parts):
        h = hashlib.sha256()
        for p in parts:
            p = p if isinstance(p, bytes) else repr(p).encode()
            h.update(len(p).to_bytes(8, "big") + p)
        return h.digest()

    def attribute(a):
        if a.type == onnx.AttributeProto.TENSOR:
            t = numpy_helper.to_array(a.t)
            return digest(a.name, a.type, t.dtype.str, t.shape, t.tobytes())
        if a.type in (onnx.AttributeProto.GRAPH, onnx.AttributeProto.GRAPHS):
            raise ValueError("graph with subgraphs")
        return digest(a.name, a.type, a.f, a.i, a.s, list(a.floats), list(a.ints), list(a.strings))

    g = proto.graph
    if len(g.output) != 1 or len(g.sparse_initializer) or len(proto.functions):
        raise ValueError("graph of another form")
    known = {"": digest("no input")}
    for v in g.input:
        t = v.type.tensor_type
        known[v.name] = digest("input", t.elem_type, [d.dim_value for d in t.shape.dim])
    for i in g.initializer:
        # the exporter numbers the matrices of a MatMul, e.g. onnx::MatMul_293
        name = "matrix" if i.name.startswith("onnx::MatMul_") else i.name
        value = b"" if i.data_type == onnx.TensorProto.FLOAT else numpy_helper.to_array(i).tobytes()
        known[i.name] = digest("weight", name, i.data_type, list(i.dims), value)
    for n in g.node:                                      # in topological order
        d = digest(n.op_type, n.domain, sorted(attribute(a) for a in n.attribute),
                   [known[x] for x in n.input], len(n.output))
        for k, o in enumerate(n.output):
            known[o] = digest(d, k)
    opsets = sorted((o.domain, o.version) for o in proto.opset_import)
    return digest(opsets, known[g.output[0].name]).hex()


def bn_affine(nodes, inits, prefix):
    """Fold a BatchNorm (weight/bias/running_mean/running_var) to per-channel
    (scale, shift) so y = scale*x + shift -- an exact affine map in eval mode.
    Epsilon is the one of the node (1e-5 is the default of ONNX)."""
    node, = [n for n in nodes
             if n.op_type == "BatchNormalization" and prefix + ".weight" in n.input]
    eps = next((a.f for a in node.attribute if a.name == "epsilon"), 1e-5)
    w, b, rm, rv = ([Decimal(float(x)) for x in arr(inits[f"{prefix}.{k}"])]
                    for k in ("weight", "bias", "running_mean", "running_var"))
    # b and scale*rm may cancel, so the shift is computed with many digits and rounded
    # once. The bounds allow for errors relative to the numbers in the bundle only.
    with localcontext() as ctx:
        ctx.prec = 400
        scale = [wi / (v + Decimal(eps)).sqrt() for wi, v in zip(w, rv)]
        shift = [float(bi - si * m) for bi, si, m in zip(b, scale, rm)]
    scale, shift = np.array([float(x) for x in scale]), np.array(shift)
    return scale, shift


def dense(nodes, inits, bias):
    """(weight, bias) of the MatMul whose result the given bias is added to. The order
    of the nodes says nothing: Q and K may come in either order. Raises if the graph
    looks different, so that no bundle is written."""
    add, = [n for n in nodes if n.op_type == "Add" and bias in n.input]
    mm, = [n for n in nodes if set(n.output) & set(add.input)]
    if mm.op_type != "MatMul" or mm.input[0] in inits or mm.input[1] not in inits:
        raise ValueError(f"{bias} is not added to a product with a weight matrix")
    return arr(inits[mm.input[1]]), arr(inits[bias])      # (in, out), (out,)


def extract_one(onnx_path, mean=MEAN, std=STD):
    """Parse ONE benchmark ONNX into the weights-only field dict ViTReach.load wants."""
    with open(onnx_path, "rb") as f:
        source = f.read()
    proto = onnx.load_model_from_string(source)
    if fingerprint(proto) not in KNOWN:
        raise ValueError("not one of the known graphs: " + ", ".join(KNOWN.values()))
    nodes = proto.graph.node
    inits = {i.name: i for i in proto.graph.initializer}

    # architecture scalars, inferred from the initializers (no config dict)
    pos = arr(inits["0.positions"])                       # (N, E)
    proj_w = arr(inits["0.projection.weight"])            # (E, 3, p, p)
    N, E = pos.shape
    patch = proj_w.shape[-1]
    depth = len({k.split(".")[1] for k in inits
                 if k.startswith("1.") and ".0.fn.0.norm.weight" in k})

    out = {
        # copy of the file, so that i_vit_sound_unsat can tell that the weights belong to it
        "onnx_bytes": np.frombuffer(source, dtype=np.uint8),
        "patch": patch,
        "depth": depth,
        "dim": E,             # 48
        "heads": 3,           # fixed by the benchmark family (ViT_BN)
        "dim_head": 16,
        "mean": mean,
        "std": std,
        # patch-embed + token bookkeeping
        "proj_w": proj_w,                                 # (E,3,p,p)
        "proj_b": arr(inits["0.projection.bias"]),        # (E,)
        "cls": arr(inits["0.cls_token"]).reshape(-1),     # (E,)
        "pos": pos,                                        # (N,E)
    }

    # weight-bearing MatMuls: per block Q,K,V,out,ff.l0,ff.l3. (QK^T and A*V have
    # activation inputs on both sides.) ONNX MatMul weight is (in,out); stored
    # ONNX-native (ViTReach does Xt*Mw, so no transpose).
    n_mm = sum(n.op_type == "MatMul" and any(x in inits for x in n.input) for n in nodes)
    if n_mm != 6 * depth:
        raise ValueError(f"expected {6*depth} weight-matmuls, got {n_mm}")

    blocks = []
    for i in range(depth):
        blk = {}
        att, ff = f"1.{i}.0.fn", f"1.{i}.1.fn"
        blk["bn1_scale"], blk["bn1_shift"] = bn_affine(nodes, inits, att + ".0.norm")
        blk["Mq"], blk["bq"] = dense(nodes, inits, att + ".1.query.bias")
        blk["Mk"], blk["bk"] = dense(nodes, inits, att + ".1.key.bias")
        blk["Mv"], blk["bv"] = dense(nodes, inits, att + ".1.value.bias")
        blk["Mo"], blk["bo"] = dense(nodes, inits, att + ".1.out.bias")
        blk["bn2_scale"], blk["bn2_shift"] = bn_affine(nodes, inits, ff + ".0.norm")
        blk["ff1_W"], blk["ff1_b"] = dense(nodes, inits, ff + ".1.0.bias")
        blk["ff2_W"], blk["ff2_b"] = dense(nodes, inits, ff + ".1.3.bias")
        blocks.append(blk)
    out["blocks"] = blocks

    # head: BN (folded) + linear. head_W is (10,E) = torch (out,in), used directly.
    out["head_bn_scale"], out["head_bn_shift"] = bn_affine(nodes, inits, "2.1")
    out["head_W"] = arr(inits["2.2.weight"])              # (10,E)
    out["head_b"] = arr(inits["2.2.bias"])                # (10,)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("onnx", help="path to ONE benchmark .onnx")
    ap.add_argument("mat", help="output weights-only .mat path")
    ap.add_argument("--mean", type=float, nargs=3, default=None)
    ap.add_argument("--std", type=float, nargs=3, default=None)
    a = ap.parse_args()
    mean = np.array(a.mean, dtype=np.float64) if a.mean else MEAN
    std = np.array(a.std, dtype=np.float64) if a.std else STD
    out = extract_one(a.onnx, mean=mean, std=std)
    savemat(a.mat, out, do_compression=True)
    b0 = out["blocks"][0]
    print(f"[{a.onnx}] depth={out['depth']} patch={out['patch']} dim={out['dim']} "
          f"N={out['pos'].shape[0]} proj_w{out['proj_w'].shape} "
          f"Mq{b0['Mq'].shape} ff1_W{b0['ff1_W'].shape} head_W{out['head_W'].shape} "
          f"-> {a.mat}")


if __name__ == "__main__":
    main()

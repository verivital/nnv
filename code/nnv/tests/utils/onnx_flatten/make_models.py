"""Writes the small ONNX models of test_matlab2nnv_format_layers.m, with one input and its onnxruntime output."""
import json
from pathlib import Path

import numpy as np
import onnx
import onnxruntime
from onnx import TensorProto, helper, numpy_helper

HERE = Path(__file__).parent
SHAPE = [1, 2, 7, 5]  # H, W and C differ, so a wrong element order changes the output


def write(name, flatten_node, extra=()):
    rng = np.random.default_rng(0)
    weights = {
        "W": rng.normal(size=(3, 2, 3, 3)),
        "B": rng.normal(size=3),
        "G": rng.normal(size=(4, 45)),
        "D": rng.normal(size=4),
    }
    init = [numpy_helper.from_array(v.astype(np.float32), k) for k, v in weights.items()] + list(extra)
    nodes = [
        helper.make_node("Conv", ["x", "W", "B"], ["c"]),
        helper.make_node("Relu", ["c"], ["r"]),
        flatten_node,
        helper.make_node("Gemm", ["f", "G", "D"], ["y"], transB=1),
    ]
    graph = helper.make_graph(
        nodes, name,
        [helper.make_tensor_value_info("x", TensorProto.FLOAT, SHAPE)],
        [helper.make_tensor_value_info("y", TensorProto.FLOAT, [1, 4])], init)
    model = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 13)], ir_version=8)
    onnx.checker.check_model(model)
    onnx.save(model, HERE / f"{name}.onnx")
    x = rng.normal(size=SHAPE).astype(np.float32)
    y = onnxruntime.InferenceSession(model.SerializeToString()).run(None, {"x": x})[0]
    data = {"shape": SHAPE, "x": x.ravel().tolist(), "y": y.ravel().tolist()}
    (HERE / f"{name}.json").write_text(json.dumps(data) + "\n")


write("conv_flatten_fc", helper.make_node("Flatten", ["r"], ["f"], axis=1))
write("conv_reshape_fc", helper.make_node("Reshape", ["r", "s"], ["f"]),
      [numpy_helper.from_array(np.array([1, -1], np.int64), "s")])

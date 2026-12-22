Utilities
=========

.. rst-class:: lead

   Network loading, format conversion, verification helpers, and diagnostic
   functions.

----

Network Loading & Conversion
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Function
     - Description
   * - ``net = matlab2nnv(Mnetwork)``
     - Convert MATLAB SeriesNetwork, DAGNetwork, dlnetwork, or LayerGraph to NNV NN object
   * - ``net = onnx2nnv(onnxFile)``
     - Import ONNX network directly to NNV format
   * - ``net = load_NN_from_mat(matFile)``
     - Load network from .mat file

Specification & Verification
-----------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Function
     - Description
   * - ``[lb, ub, prop] = load_vnnlib(file)``
     - Parse VNNLIB file. Returns input bounds and output HalfSpace properties.
   * - ``result = verify_specification(reachSet, property)``
     - Check if reachable set satisfies property. Returns: 0=property failed (unsafe),
       1=property satisfied (safe), 2=unknown.
   * - ``export2vnnlib(lb, ub, prop, file)``
     - Export specification to VNNLIB format.

LP Solving
----------

.. code-block:: matlab

   [fval, exitflag, x] = lpsolver(f, A, b, Aeq, beq, lb, ub, solver, opts)

Unified LP interface supporting ``'linprog'``, ``'glpk'``, and ``'gurobi'``.
Handles automatic fallback between solvers. Large LPs without equality constraints
are first tried over the variables that ``f`` depends on (``cone_lp``), with the
same result. Pass ``'full'`` as ``opts`` to solve the complete LP.

.. code-block:: matlab

   fval = lp_mins(F, A, b, lb, ub, lp_solver)

Minimizes ``F(i, :)*x`` for every row ``i``, with many cone LPs per solver call.

Diagnostics & Info
------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Function
     - Description
   * - ``check_nnv_setup()``
     - Diagnostic tool: checks MATLAB version, toolboxes, submodules, Python env
   * - ``v = NNVVERSION()``
     - Returns version string (e.g., ``'NNV v3.0.0'``)
   * - ``path = nnvroot()``
     - Returns NNV installation root path
   * - ``python_path = cp_env()``
     - Returns path to Python executable for conformal prediction

Weight Perturbation (WPutils)
-----------------------------

``WPutils`` is a static class. All methods are called as ``WPutils.method_name(...)``.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Method
     - Description
   * - ``WPutils.get_weights_range(net, layer_no)``
     - Get the weight range (max - min) for a layer
   * - ``WPutils.print_layers_info(net)``
     - Display layer information for all layers
   * - ``WPutils.sample_weight_perturbed_nns(net, args)``
     - Sample networks with randomly perturbed weights

Weight perturbations are specified per-layer via the ``weightPerturb`` property
on ``FullyConnectedLayer`` and ``Conv2DLayer``. Each row of ``weightPerturb`` is
``[linear_index, lower_bound, upper_bound]``.

Probabilistic Verification
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Function
     - Description
   * - ``result = verify_robustness_cp(net, IS, reachOptions, target, nClasses)``
     - Conformal prediction robustness verification
   * - ``spec = CP_specification(coverage, confidence)``
     - Compute required sample sizes for CP verification
   * - ``reachSet = Prob_reach(net, IS, reachOptions)``
     - Main probabilistic reachability driver
   * - ``cert = verify_clopper_pearson(net, inputs, unsafe, options)``
     - Bound the probability that a random input violates a property
   * - ``[R, cert] = reach_clopper_pearson(net, inputs, options)``
     - Probabilistic reachable set with a Clopper-Pearson certificate
   * - ``cert = verify_scenario(net, inputs, unsafe, options)``
     - Property certificate with the scenario bound
   * - ``[R, cert] = reach_scenario(net, inputs, options)``
     - Smallest box around all samples, certified by the scenario approach
   * - ``p = scenario_upper(k, n, beta)``
     - Scenario bound for complexity ``k`` and ``n`` samples
   * - ``p = clopper_pearson_upper(k, n, beta)``
     - Exact upper confidence limit for ``k`` violations in ``n`` draws

Theoretical Foundations
=======================

.. rst-class:: lead

   Mathematical details behind NNV's verification algorithms,
   set representations, and guarantee frameworks.

----

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Star Set Reachability
      :link: star-reachability
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      Star set definitions, exact and approximate reachability
      algorithms, and ReLU splitting strategies.

   .. grid-item-card:: ImageStar & VolumeStar
      :link: imagestar-volumestar
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      Extending Star sets to 2D images, 3D volumes, and video data
      for CNN and 3D-CNN verification.

   .. grid-item-card:: Probabilistic Verification
      :link: probabilistic
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      Conformal inference, surrogate models, and formal
      coverage-confidence guarantees.

   .. grid-item-card:: GNN Reachability
      :link: gnn-reachability
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      GraphStar sets, GCN and GINE reachability, subgraph
      verification, and soundness guarantees.

   .. grid-item-card:: Weight Perturbation (ModelStar)
      :link: weight-perturbation
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      Perturbation maps, exact and over-approximate reachability
      under parameter uncertainty from quantization and hardware faults.

   .. grid-item-card:: Fairness Verification
      :link: fairness
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      Counterfactual fairness, individual fairness, and the
      Verified Fairness score.

   .. grid-item-card:: KANs and Neural CBFs
      :link: kan-cbf
      :link-type: doc
      :class-card: sd-border-0 sd-shadow-sm

      Certified spline bounds, shared branching, barrier conditions
      and gradient bounds.

.. toctree::
   :maxdepth: 2
   :hidden:

   star-reachability
   imagestar-volumestar
   probabilistic
   gnn-reachability
   weight-perturbation
   fairness
   kan-cbf

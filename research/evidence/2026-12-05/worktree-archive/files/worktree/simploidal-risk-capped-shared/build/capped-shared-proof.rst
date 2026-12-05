.. prf:corollary:: Skipping shared counts that cannot fit a total cap
   :label: cor-finite-design-robust-shared-face-total-cap

   After applying the unary floors and allocating disjoint
   profiles, suppose the remaining binding profiles share only
   one fitted face. Let its count be :math:`x` and let
   :math:`P` be the sum of all other floors. For a total cap
   :math:`B`, every private block can use at most its floor
   total plus :math:`B-x-P` rows above those floors.

   For profile :math:`j`, denote the least private risk at
   that maximum private budget by :math:`q_j`. Let
   :math:`a_j>0` be its shared coefficient and :math:`\tau_j`
   its target. If :math:`q_j\geq\tau_j`, there is no feasible
   shared count at least :math:`x` under the cap. Otherwise every
   feasible shared count at least :math:`x` is at least

   .. math::

      \left\lceil\frac{a_j}{\tau_j-q_j}\right\rceil.

   For a later count :math:`y\geq x`, the private budget can
   only decrease, so the private risk is at least :math:`q_j`.
   The claimed condition is obtained by imposing
   :math:`a_j/y+q_j\leq\tau_j`. When a block passes this test
   at the current count, its maximum private budget supplies a
   proven upper bound for the ordinary exact budget inverse.
   These checks therefore allow the search to skip an infeasible
   interval, or terminate, before solving any private problem
   above the total cap.


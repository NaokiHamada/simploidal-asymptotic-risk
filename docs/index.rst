Asymptotic risk of Bézier skeleton fitting
==========================================

These notes study unregularized, inductive least squares for Bézier
simplices, products of simplices and assembled simploidal sets. They give
the sample-size risk limit, exact coefficients and optimal allocations,
then study the coefficients as degree or dimension grows. The last part
collects comparisons with joint least squares and verification methods.

The notation :math:`M` counts the vertices of a simplex and :math:`D`
denotes its degree. A face with :math:`s` vertices has dimension
:math:`s-1` and codimension :math:`M-s`. For assembled spaces the
evaluation measure is specified separately from the sampling proportions.

.. toctree::
   :maxdepth: 3

   foundations
   nonvertex
   vertex
   comparison
   research_program
   fifth_degree_hybrid_triangle
   fifth_degree_conic_anchor_density
   fifth_degree_eight_sites_without_corners
   fifth_degree_eight_uniform_sites
   fifth_degree_sharp_uniform_higher_moments
   fifth_degree_sharp_uniform_all_counts
   fifth_degree_weak_dirichlet_exact_cutoffs
   fifth_degree_trimmed_exact_cutoffs
   certified_random_design_repair
   certified_jittered_interpolation_sites
   mixed_dimension_jitter
   paired_site_jitter
   quadratic_jitter_degeneracy
   logarithmic_jitter_allocation
   covariance_uniform_jitter
   covariance_interval_risk
   gaussian_covariance_pilots
   covariance_calibration_break_even
   reuse_gaussian_covariance_pilots
   calibrate_batch_correlation
   joint_pilot_fitting_budget
   sequential_pilot_depth
   pilot_depth_lower_bound
   optimal_pilot_transition_rate
   correlated_gaussian_replicates
   replicate_batch_budget
   matrix_replicate_batches
   candidate_batch_designs
   fractional_batch_designs
   fractional_batch_certificates
   single_control_boundary_transfer
   zdt3_dominance_certificates
   zdt3_joint_structure_fit
   zdt3_hidden_slice
   zdt3_coupled_slice
   zdt3_polynomial_slice
   paired_degree_validation
   variance_adaptive_degree_validation
   interval_degree_pilot
   tree_mixed_degree_budget
   regular_interval_graph_design
   interval_graph_design_types
   fixed_design_interval_loops
   heterogeneous_fixed_site_counts
   capped_heterogeneous_site_counts
   gap_query_design
   seam_design
   interval_noisy_boundary_design
   interval_graph_heteroscedastic_design
   pareto_oracles
   passive_topology
   projected_chart_geometry
   geometry_assignment_coordinate_reuse
   projected_singleton_identifiability
   projected_mode_switch
   projected_reset_pilot
   projected_offset_moments
   projected_scale_estimation
   projected_reference_scale
   projected_latent_axis
   projected_separated_allocation
   projected_spectral_rotation
   projected_gaussian_screening
   projected_weak_gaussian_screening
   projected_unknown_gaussian_screening
   projected_weak_direction_pilot
   projected_tail_screening
   projected_held_out_screening
   projected_angular_validation
   implicit_affine_support
   implicit_polynomial_graph_support
   parametric_implicit_endpoints
   unlabeled_union_support_validation
   refined_chart_validation_envelopes
   noisy_hausdorff_calibration
   reverse_support_validation
   anisotropic_union_validation
   wishart_repeat_deconvolution
   independent_repeat_moments
   held_out_implicit_support
   adaptive_omitted_mass_testing
   priced_omitted_mass_testing
   adaptive_repeat_calibration
   axial_adaptive_validation
   shared_validation_geometry_budget
   general_omission_budget
   exponential_omission_allocation
   noisy_chart_labels
   repeated_chart_labels
   position_dependent_chart_labels
   position_dependent_repeat_labels
   calibrating_position_dependent_labels
   nonparametric_label_calibration
   heterogeneous_proxy_reliability
   references

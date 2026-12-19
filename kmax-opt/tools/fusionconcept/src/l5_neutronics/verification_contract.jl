"""The layered gamma1 acceptance contract approved on 2026-12-02.

These declarations specify required evidence. They are not pass flags.
Raw estimates, covariance, data limitations and any subsequent constrained
estimation must remain separately inspectable in a transport receipt.
"""
function neutron_verification_contract()
    Dict{String,Any}(
        "revision"=>"2026-12-02_layered_energy_verification",
        "evaluated_library"=>"ENDF/B-VIII.0",
        "inclusive_transport"=>"coupled neutron-photon single-particle marginal transport",
        "heating_reference"=>"independently processed local and nonlocal KERMA",
        "ensemble_energy_test"=>"incident energy plus evaluated expected nuclear Q versus independent heat and escaping energy, with measured joint Monte Carlo uncertainty",
        "variance_convergence_required"=>"standard error proportional to inverse square root of histories",
        "exclusive_primary_relative_tolerance"=>1e-12,
        "mainline_macroscopic_relative_tolerance"=>1e-12,
        "nuclear_Q_account_role"=>"non_fusion",
        "nuclear_Q_in_Q_sci_numerator"=>false,
        "Q_inferred_from_transport_energy_residual"=>false,
        "microscopic_joint_distribution_claimed_for_inclusive_data"=>false,
        "event_input_evidence"=>"nuclear_event_input_audit.toml",
        "methods_reference"=>"https://docs.openmc.org/en/stable/methods/neutron_physics.html",
        "format_reference"=>"https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf")
end

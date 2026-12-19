"""Parameters for a PI controller and a first-order, slew-limited actuator.

All controller and actuator states remain ordinary differential states in the
candidate's common `StateIndex`. The helpers below provide the right-hand sides;
they do not advance a separate plant or controller simulation.
"""
struct LawPIController
    setpoint::Float64
    kp::Float64
    ki::Float64
    bias::Float64
    lower::Float64
    upper::Float64
    actuator_tau_s::Float64
    actuator_slew_per_s::Float64
    function LawPIController(; setpoint::Real, kp::Real, ki::Real, bias::Real=0.0,
                             lower::Real, upper::Real, actuator_tau_s::Real,
                             actuator_slew_per_s::Real=Inf)
        vals = Float64.((setpoint, kp, ki, bias, lower, upper, actuator_tau_s))
        all(isfinite, vals) || throw(ArgumentError("PI parameters except slew limit must be finite"))
        lo, hi, tau = vals[5], vals[6], vals[7]
        lo < hi || throw(ArgumentError("actuator lower limit must be below upper limit"))
        tau > 0 || throw(ArgumentError("actuator time constant must be positive"))
        slew = Float64(actuator_slew_per_s)
        (isfinite(slew) && slew > 0) || slew == Inf ||
            throw(ArgumentError("actuator slew limit must be positive or Inf"))
        new(vals[1], vals[2], vals[3], vals[4], lo, hi, tau, slew)
    end
end

"""Project onto explicitly supplied homogeneous half-spaces by Dykstra's method."""

function law_linear_state_sensor(y::AbstractVector{<:Real}, indices::AbstractVector{<:Integer},
                                 weights::AbstractVector{<:Real}; bias::Real=0.0)
    length(indices) == length(weights) || throw(DimensionMismatch("sensor indices and weights differ in length"))
    all(i -> 1 <= i <= length(y), indices) || throw(BoundsError(y, indices))
    all(isfinite, y) && all(isfinite, weights) && isfinite(bias) ||
        throw(ArgumentError("sensor inputs must be finite"))
    Float64(bias) + sum(Float64(weights[k]) * Float64(y[indices[k]]) for k in eachindex(indices))
end

"""Return (error, unconstrained demand, bounded command) for the candidate's PI law."""
function law_pi_command(c::LawPIController, integral_error::Real, measurement::Real)
    z, m = Float64(integral_error), Float64(measurement)
    isfinite(z) && isfinite(m) || throw(ArgumentError("PI state and measurement must be finite"))
    err = c.setpoint - m
    raw = c.bias + c.kp * err + c.ki * z
    (error=err, unconstrained=raw, command=clamp(raw, c.lower, c.upper),
     saturated=(raw < c.lower || raw > c.upper))
end

"""PI integrator derivative with conditional anti-windup at command saturation."""
function law_pi_integral_rate(c::LawPIController, integral_error::Real,
                             measurement::Real)
    demand = law_pi_command(c, integral_error, measurement)
    drives_further_into_saturation = demand.saturated &&
        (demand.unconstrained - demand.command) * (c.ki * demand.error) > 0
    drives_further_into_saturation ? 0.0 : demand.error
end

"""First-order actuator derivative with command, travel and slew limits.

The returned derivative is placed in the actuator's differential equation in
the shared residual. The actual actuator state, rather than `command`, must be
connected to the plant. Power should be evaluated from that state and the
candidate's circuit/mechanical states.
"""
function law_limited_actuator_rate(c::LawPIController, command::Real,
                                  actuator_value::Real)
    u, a = Float64(command), Float64(actuator_value)
    isfinite(u) && isfinite(a) || throw(ArgumentError("actuator command and state must be finite"))
    demand = clamp(u, c.lower, c.upper)
    raw_rate = (demand - a) / c.actuator_tau_s
    rate = clamp(raw_rate, -c.actuator_slew_per_s, c.actuator_slew_per_s)
    (a <= c.lower && rate < 0) && (rate = 0.0)
    (a >= c.upper && rate > 0) && (rate = 0.0)
    rate
end

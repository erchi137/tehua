Base.@kwdef struct OptimizerOptions
    iterations::Int = 40
    outer_iterations::Int = 3
    memory::Int = 7
    gradient_tol::Float64 = 1e-6
    feasibility_tol::Float64 = 1e-8
    initial_penalty::Float64 = 10.0
    penalty_growth::Float64 = 5.0
    armijo::Float64 = 1e-4
    max_line_search::Int = 20
    max_step_norm::Float64 = 1.0
    restoration_steps::Int = 3
end

function projected_gradient(gradient, z, lower, upper)
    map(gradient, z, lower, upper) do g, x, lo, hi
        (x <= lo && g > 0 || x >= hi && g < 0) ? 0.0 : g
    end
end

# Minimize distance to target under physical rows and coordinate bounds.
# Bound normals are stored as signs rather than dense unit vectors. Only
# independent active physical normals on the free coordinates enter the QR.
function joint_projection(target, normals, limits, lower, upper)
    n, count_rows = size(normals)
    physical = copy(normals)
    bounds = copy(limits)
    for j in 1:count_rows
        normal = view(physical, :, j)
        magnitude = norm(normal)
        if iszero(magnitude)
            bounds[j] <= 0 || return nothing
        else
            normal ./= magnitude
            bounds[j] /= magnitude
        end
    end
    point = clamp.(target, lower, upper)
    box = zeros(Int8, n)
    box_dual = zeros(n)
    for i in 1:n
        if lower[i] == upper[i]
            box[i] = 2  # An equality face has an unrestricted multiplier.
        elseif target[i] < lower[i]
            box[i] = 1
            box_dual[i] = lower[i] - target[i]
        elseif target[i] > upper[i]
            box[i] = -1
            box_dual[i] = target[i] - upper[i]
        end
    end
    active = Int[]
    dual = Float64[]
    active_rows = falses(count_rows)
    scale = norm(target, Inf)
    rank_floor = 32eps(Float64)
    steps_left = 8 * (n + count_rows + 1)
    normal = zeros(n)
    while steps_left > 0
        scale = max(scale, norm(point, Inf))
        row, coordinate, side, worst = 0, 0, Int8(0), 0.0
        for j in 1:count_rows
            active_rows[j] && continue
            gap = bounds[j] - dot(view(physical, :, j), point)
            tolerance = 64eps(Float64) * max(scale, abs(bounds[j]))
            if gap > max(worst, tolerance)
                row, worst = j, gap
            end
        end
        for i in 1:n
            iszero(box[i]) || continue
            if lower[i] - point[i] > worst
                row, coordinate, side, worst = 0, i, Int8(1), lower[i] - point[i]
            end
            if point[i] - upper[i] > worst
                row, coordinate, side, worst = 0, i, Int8(-1), point[i] - upper[i]
            end
        end
        if iszero(row) && iszero(coordinate)
            point .= clamp.(point, lower, upper)
            # Roundoff here governs this affine solve only. A restoration is
            # still accepted solely by exact nonlinear manufacturing checks.
            scale = max(scale, norm(point, Inf))
            all(j -> bounds[j] - dot(view(physical, :, j), point) <=
                128eps(Float64) * max(scale, abs(bounds[j])), 1:count_rows) || return nothing
            return point
        end
        if iszero(row)
            fill!(normal, 0.0)
            normal[coordinate] = side
            bound = side == 1 ? lower[coordinate] : -upper[coordinate]
        else
            normal .= view(physical, :, row)
            bound = bounds[row]
        end

        incoming_dual = 0.0
        while steps_left > 0
            steps_left -= 1
            free = findall(iszero, box)
            tangent = zeros(n)
            if isempty(active)
                coefficients = Float64[]
                residual = normal
                tangent[free] .= normal[free]
            else
                k = length(active)
                factor = qr(physical[free, active])
                components = factor.Q' * normal[free]
                coefficients = UpperTriangular(factor.R) \ view(components, 1:k)
                residual = normal - view(physical, :, active) * coefficients
                components[1:k] .= 0.0
                tangent[free] = factor.Q * components
            end
            tangent_squared = sum(abs2, tangent)
            primal_step = tangent_squared > rank_floor^2 ?
                max(0.0, bound - dot(normal, point)) / tangent_squared : Inf
            dual_step, drop_row, drop_box = Inf, 0, 0
            for j in eachindex(dual)
                coefficient = coefficients[j]
                if coefficient > 0.0 && dual[j] / coefficient < dual_step
                    dual_step, drop_row = dual[j] / coefficient, j
                end
            end
            for i in 1:n
                abs(box[i]) == 1 || continue
                coefficient = box[i] * residual[i]
                if coefficient > 0.0 && box_dual[i] / coefficient < dual_step
                    dual_step, drop_row, drop_box = box_dual[i] / coefficient, 0, i
                end
            end
            step = min(primal_step, dual_step)
            isfinite(step) || return nothing
            point .+= step .* tangent
            dual .= max.(0.0, dual .- step .* coefficients)
            for i in 1:n
                abs(box[i]) == 1 || continue
                box_dual[i] = max(0.0, box_dual[i] - step * box[i] * residual[i])
            end
            incoming_dual += step
            all(isfinite, point) && isfinite(incoming_dual) || return nothing
            if primal_step <= dual_step
                if iszero(row)
                    point[coordinate] = side * bound
                    box[coordinate], box_dual[coordinate] = side, incoming_dual
                else
                    push!(active, row)
                    push!(dual, incoming_dual)
                    active_rows[row] = true
                end
                break
            elseif iszero(drop_row)
                box[drop_box], box_dual[drop_box] = 0, 0.0
            else
                active_rows[active[drop_row]] = false
                deleteat!(active, drop_row)
                deleteat!(dual, drop_row)
            end
        end
    end
    nothing
end

function feasible_direction(direction, z, lower, upper, state, hard, scale, near_active)
    active_rows = filter(i -> state.margins[i] <= near_active, collect(hard))
    isempty(active_rows) && return -projected_gradient(-direction, z, lower, upper)
    normals = scale .* permutedims(state.jacobian[active_rows, :])
    tangent_lower = ifelse.(z .<= lower, 0.0, -Inf)
    tangent_upper = ifelse.(z .>= upper, 0.0, Inf)
    joint_projection(direction, normals, zeros(length(active_rows)), tangent_lower, tangent_upper)
end

function lbfgs_direction(gradient, displacements, gradient_changes)
    work = copy(gradient)
    count = length(displacements)
    weights = zeros(count)
    inverses = zeros(count)
    for i in count:-1:1
        s, y = displacements[i], gradient_changes[i]
        inverses[i] = inv(dot(s, y))
        weights[i] = inverses[i] * dot(s, work)
        work .-= weights[i] .* y
    end
    if count > 0
        s, y = last(displacements), last(gradient_changes)
        work .*= dot(s, y) / dot(y, y)
    end
    for i in 1:count
        s, y = displacements[i], gradient_changes[i]
        work .+= (weights[i] - inverses[i] * dot(y, work)) .* s
    end
    -work
end

function constraint_state(constraints, x, gradients)
    applicable(constraints, x, gradients) ? constraints(x, gradients) : constraints(x)
end

function check_constraint_state(state, names, parameters; gradients)
    state.names == names && length(state.margins) == length(names) ||
        throw(DimensionMismatch("constraint names and row ordering must stay fixed"))
    if gradients
        size(state.jacobian) == (length(names), parameters) ||
            throw(DimensionMismatch("constraint Jacobian must have one row per margin"))
        all(isfinite, state.jacobian) || throw(DomainError(state.jacobian, "nonfinite constraint gradient"))
    end
    nothing
end

hard_feasible(state, hard) = all(isfinite, state.margins) &&
    all(i -> state.margins[i] >= 0, hard)

function restore_hard_trial(constraints, proposed_z, trial, z, state, hard, scale,
        lower, upper, lower_z, upper_z, names, attempts)
    # Restore the hard rows together. Keeping already feasible rows in the
    # affine model prevents one correction from undoing another constraint.
    radius = 0.45 * norm(proposed_z - z)
    corrected_z = copy(proposed_z)
    normals = state.jacobian
    for attempt in 1:attempts
        all(isfinite, trial.margins) || return nothing
        hard_margins = trial.margins[hard]
        bounds = -hard_margins
        reserve = min.(max.(bounds, 0.0) ./ 16, 1e-9)
        rows = scale .* permutedims(normals[hard, :])
        correction_lower = lower_z .- corrected_z
        correction_upper = upper_z .- corrected_z
        origin = zeros(length(z))
        correction = joint_projection(origin, rows, bounds + reserve, correction_lower, correction_upper)
        if correction === nothing
            # An exact active intersection may have no room for an inward
            # numerical reserve. The original feasibility gate still applies.
            correction = joint_projection(origin, rows, bounds, correction_lower, correction_upper)
        end
        correction === nothing && return nothing
        next_z = clamp.(corrected_z .+ correction, lower_z, upper_z)
        norm(next_z - proposed_z) <= radius && next_z != corrected_z || return nothing
        corrected_z = next_z
        corrected_x = clamp.(corrected_z .* scale, lower, upper)
        trial = constraint_state(constraints, corrected_x, false)
        check_constraint_state(trial, names, length(z); gradients=false)
        hard_feasible(trial, hard) && return (corrected_z, corrected_x, trial)
        if attempt < attempts && all(isfinite, trial.margins)
            full = hasproperty(trial, :jacobian) && trial.jacobian !== nothing ? trial :
                constraint_state(constraints, corrected_x, true)
            all(isfinite, full.jacobian) || return nothing
            check_constraint_state(full, names, length(z); gradients=true)
            full.margins == trial.margins || error("constraint margins must agree with and without gradients")
            normals = full.jacobian
        end
    end
    nothing
end

function augmented_value(value, margins, multipliers, penalty)
    effective_multipliers = max.(0.0, multipliers .- penalty .* margins)
    # Stable difference of squares when an active margin is close to zero.
    quadratic = dot(effective_multipliers .- multipliers, effective_multipliers .+ multipliers)
    value + quadratic / (2penalty), effective_multipliers
end

maximum_violation(margins) = max(0.0, -minimum(margins; init=0.0))

"""Minimize a differentiable objective subject to box bounds and margins ≥ 0.

All constraint rows are hard by default. Selected soft rows can be treated by the
inequality augmented Lagrangian. Hard rows are checked before evaluating the
objective at a trial point. Scaling uses `x = z .* scale`.
"""
function optimize(objective, constraints, x0; lower=fill(-Inf, length(x0)),
        upper=fill(Inf, length(x0)), scale=ones(length(x0)),
        options=OptimizerOptions(), hard_constraints=:all)
    n = length(x0)
    n > 0 && length(lower) == length(upper) == length(scale) == n ||
        throw(DimensionMismatch("parameter bounds and scale must match the initial vector"))
    all(isfinite, x0) && all(isfinite, scale) && all(>(0), scale) && all(lower .<= upper) &&
        all(lower .< Inf) && all(upper .> -Inf) || throw(ArgumentError("invalid parameter bounds or scale"))
    o = options
    min(o.iterations, o.outer_iterations, o.memory, o.max_line_search) > 0 && o.restoration_steps >= 0 &&
        all(isfinite, (o.gradient_tol, o.feasibility_tol, o.initial_penalty,
            o.penalty_growth, o.armijo, o.max_step_norm)) &&
        min(o.gradient_tol, o.feasibility_tol, o.initial_penalty, o.max_step_norm) > 0 &&
        o.penalty_growth > 1 && 0 < o.armijo < 1 || throw(ArgumentError("invalid optimizer options"))

    lower_z = Float64.(lower ./ scale)
    upper_z = Float64.(upper ./ scale)
    z = clamp.(Float64.(x0 ./ scale), lower_z, upper_z)
    x = clamp.(z .* scale, lower, upper)
    state = constraint_state(constraints, x, true)
    names = copy(state.names)
    check_constraint_state(state, names, n; gradients=true)
    hard = hard_constraints === :all ? eachindex(names) : collect(Int, hard_constraints)
    all(index -> index in eachindex(names), hard) || throw(ArgumentError("invalid hard constraint index"))
    hard_feasible(state, hard) ||
        throw(DomainError(state.margins, "initial design violates a hard constraint"))
    value, gradient = objective(x)
    length(gradient) == n || throw(DimensionMismatch("objective gradient must match the parameter vector"))
    isfinite(value) && all(isfinite, gradient) || throw(DomainError(value, "initial objective is nonfinite"))
    history = NamedTuple[]
    multipliers = zeros(length(names))
    penalty = o.initial_penalty
    previous_violation = maximum_violation(state.margins)
    status = :iteration_limit
    restored_steps = 0

    for outer in 1:o.outer_iterations
        augmented, active = augmented_value(value, state.margins, multipliers, penalty)
        augmented_gradient = (gradient - transpose(state.jacobian) * active) .* scale
        displacements = Vector{Float64}[]
        gradient_changes = Vector{Float64}[]
        for iteration in 0:o.iterations
            # Project onto nearby hard faces too, so one active limit does not
            # block descent in unrelated dimensions. Trial checks enforce the
            # actual nonlinear constraints irrespective of the linearization.
            near_active = max(sqrt(eps(Float64)), 10o.feasibility_tol)
            projected_descent = feasible_direction(-augmented_gradient, z, lower_z, upper_z,
                state, hard, scale, near_active)
            if projected_descent === nothing
                status = :direction_projection_failed
                break
            end
            pg = -projected_descent
            violation = maximum_violation(state.margins)
            push!(history, (; outer, iteration, value, augmented_value=augmented,
                max_violation=violation, projected_gradient_norm=norm(pg, Inf), penalty, restored_steps))
            if norm(pg, Inf) <= o.gradient_tol
                status = violation <= o.feasibility_tol ? :converged : :infeasible_stationary
                break
            end
            status = :iteration_limit
            iteration == o.iterations && break
            direction = feasible_direction(lbfgs_direction(pg, displacements, gradient_changes),
                z, lower_z, upper_z, state, hard, scale, near_active)
            if direction === nothing ||
                    dot(augmented_gradient, direction) >= -eps(Float64) * norm(pg) * norm(direction)
                direction = projected_descent
                empty!(displacements)
                empty!(gradient_changes)
            end
            direction .*= min(1.0, o.max_step_norm / norm(direction, Inf))
            next = nothing
            for attempt in 0:o.max_line_search-1
                candidate_z = clamp.(z .+ exp2(-attempt) .* direction, lower_z, upper_z)
                step = candidate_z - z
                slope = dot(augmented_gradient, step)
                slope < 0 || continue
                candidate_x = clamp.(candidate_z .* scale, lower, upper)
                trial = constraint_state(constraints, candidate_x, false)
                check_constraint_state(trial, names, n; gradients=false)
                restored = !hard_feasible(trial, hard)
                if restored
                    corrected = restore_hard_trial(constraints, candidate_z, trial, z, state, hard, scale,
                        lower, upper, lower_z, upper_z, names, o.restoration_steps)
                    corrected === nothing && continue
                    candidate_z, candidate_x, trial = corrected
                    step = candidate_z - z
                    slope = dot(augmented_gradient, step)
                    slope < 0 || continue
                end
                next_value, next_gradient = objective(candidate_x)
                isfinite(next_value) && all(isfinite, next_gradient) || continue
                next_augmented, active = augmented_value(next_value, trial.margins, multipliers, penalty)
                next_augmented <= augmented + o.armijo * slope || continue
                full = hasproperty(trial, :jacobian) && trial.jacobian !== nothing ? trial :
                    constraint_state(constraints, candidate_x, true)
                check_constraint_state(full, names, n; gradients=true)
                full.margins == trial.margins || error("constraint margins must agree with and without gradients")
                next_augmented_gradient = (next_gradient - transpose(full.jacobian) * active) .* scale
                next = (; candidate_z, candidate_x, step, full, next_value, next_gradient,
                    next_augmented, next_augmented_gradient, restored)
                break
            end
            if next === nothing
                status = :line_search_stalled
                break
            end
            y = next.next_augmented_gradient - augmented_gradient
            if dot(next.step, y) > sqrt(eps(Float64)) * norm(next.step) * norm(y)
                length(displacements) == o.memory && (popfirst!(displacements); popfirst!(gradient_changes))
                push!(displacements, next.step)
                push!(gradient_changes, y)
            end
            z, x, state = next.candidate_z, next.candidate_x, next.full
            value, gradient = next.next_value, next.next_gradient
            augmented, augmented_gradient = next.next_augmented, next.next_augmented_gradient
            restored_steps += next.restored
        end
        violation = maximum_violation(state.margins)
        (status in (:converged, :direction_projection_failed) ||
            (violation <= o.feasibility_tol && status == :line_search_stalled)) && break
        multipliers = max.(0.0, multipliers .- penalty .* state.margins)
        if violation > o.feasibility_tol && violation >= previous_violation / 2
            penalty *= o.penalty_growth
        end
        previous_violation = violation
    end
    margins = state.margins
    feasible = maximum_violation(margins) <= o.feasibility_tol
    (;x, value, names, margins, feasible, history, status, restored_steps)
end

const PARETO_AXES = ("alpha_boris_retention", "deuteron_boris_retention", "fieldline_retention",
    "magnetic_energy_efficiency", "mainline_worst_normalized_engineering_margin")

"""Indices of complete, finite, nondominated five-axis records. All axes maximize."""
function pareto_indices(scores)
    all(row -> length(row) == length(PARETO_AXES), scores) ||
        throw(DimensionMismatch("each design must declare all five Pareto axes"))
    comparable = filter(i -> all(value -> value isa Real && isfinite(value), scores[i]), eachindex(scores))
    filter(comparable) do i
        !any(comparable) do j
            i != j && all(a >= b for (a, b) in zip(scores[j], scores[i])) &&
                any(a > b for (a, b) in zip(scores[j], scores[i]))
        end
    end
end

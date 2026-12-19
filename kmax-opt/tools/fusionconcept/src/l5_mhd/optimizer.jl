function lbfgs_direction(gradient,steps,changes)
    q = copy(gradient)
    count = length(steps)
    α = zeros(count)
    for j in count:-1:1
        α[j] = dot(steps[j],q)/dot(steps[j],changes[j])
        q .-= α[j].*changes[j]
    end
    if count > 0
        q .*= dot(steps[end],changes[end])/dot(changes[end],changes[end])
    end
    for j in 1:count
        β = dot(changes[j],q)/dot(steps[j],changes[j])
        q .+= (α[j]-β).*steps[j]
    end
    -q
end

function projected_line_search(x,direction,project,evaluate,value,gradient)
    for k in 0:8
        scale = 2.0^(-k)
        trial = project(x+scale*direction)
        displacement = dot(gradient,trial-x)
        displacement < 0 || continue
        probe = evaluate(trial,false)
        probe === nothing && continue
        if probe.value <= value+1e-4*displacement
            return trial,probe.measurement
        end
    end
    nothing
end

"""Projected L-BFGS subproblem with a finite, feasible line-search budget."""
function projected_lbfgs(start,project,evaluate;iterations=6,memory=4)
    x = project(start)
    current = evaluate(x,true)
    current === nothing && return nothing
    steps,changes = Vector{Float64}[],Vector{Float64}[]
    trace = [current.value]
    for _ in 1:iterations
        gradient = current.gradient
        gradient_direction = -gradient*(0.35/max(sum(abs,gradient),eps(Float64)))
        direction = isempty(steps) ? gradient_direction : lbfgs_direction(gradient,steps,changes)
        line = projected_line_search(x,direction,project,evaluate,current.value,gradient)
        if line === nothing && !isempty(steps)
            empty!(steps)
            empty!(changes)
            line = projected_line_search(x,gradient_direction,project,evaluate,current.value,gradient)
        end
        line === nothing && break
        accepted,measured = line
        next = evaluate(accepted,true,measured)
        next === nothing && break
        s,y = accepted-x,next.gradient-gradient
        if dot(s,y) > 1e-10*norm(s)*norm(y)
            push!(steps,s)
            push!(changes,y)
            if length(steps) > memory
                popfirst!(steps)
                popfirst!(changes)
            end
        end
        x,current = accepted,next
        push!(trace,current.value)
    end
    (; coefficients=x, measurement=current.measurement, trace)
end

function positive_constraint(values,multipliers,penalty)
    shifted = max.(0.0,multipliers.+penalty.*values)
    sum(abs2,shifted)/(2penalty)-sum(abs2,multipliers)/(2penalty),shifted
end

"""Pareto comparison with one declared direction per measured dimension."""
function pareto_indices(rows,directions)
    features = [directions.*row for row in rows]
    supported = Int[]
    for (i,row) in enumerate(features)
        dominated = any(enumerate(features)) do (j,other)
            i != j && all(other .>= row) && any(other .> row)
        end
        !dominated && push!(supported,i)
    end
    supported
end

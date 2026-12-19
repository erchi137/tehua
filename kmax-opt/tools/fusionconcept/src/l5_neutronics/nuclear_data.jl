"""A tabulation from an ENDF-6 TAB1 record, with its original interpolation laws.

This is an evaluated-data reader, not resonance reconstruction or Doppler
broadening. In particular, a raw MF=3 table may be a background cross section.
See the ENDF-102 (2023) specification, sections 0.6.4 and 3.2:
https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf
"""
struct ENDFTabulation
    x::Vector{Float64}
    y::Vector{Float64}
    breakpoints::Vector{Int}
    interpolation::Vector{Int}

    function ENDFTabulation(x, y, breakpoints, interpolation)
        xx, yy = Float64.(x), Float64.(y)
        ends, laws = Int.(breakpoints), Int.(interpolation)
        length(xx) == length(yy) >= 2 || throw(DimensionMismatch("ENDF tabulation points"))
        !isempty(ends) && length(ends) == length(laws) ||
            throw(DimensionMismatch("ENDF interpolation regions"))
        all(isfinite, xx) && all(isfinite, yy) && issorted(xx) ||
            throw(ArgumentError("ENDF points must be finite and ordered"))
        all(>(0), diff(ends)) && first(ends) >= 2 && last(ends) == length(xx) ||
            throw(ArgumentError("ENDF interpolation endpoints do not cover the table"))
        all(law -> law in 1:5, laws) || throw(ArgumentError("unsupported ENDF interpolation law"))
        for i in 1:length(xx)-1
            law = laws[searchsortedfirst(ends, i + 1)]
            law in (3, 5) && !(xx[i] > 0 && xx[i+1] > 0) &&
                throw(ArgumentError("logarithmic abscissa interpolation requires positive points"))
            law in (4, 5) && !(yy[i] > 0 && yy[i+1] > 0) &&
                throw(ArgumentError("logarithmic ordinate interpolation requires positive values"))
        end
        new(xx, yy, ends, laws)
    end
end

"""Read ENDF floating point fields, including the implicit exponent marker."""
function endf_number(field::AbstractString)
    token = strip(field)
    isempty(token) && return 0.0
    token = replace(token, 'D' => 'E', 'd' => 'E')
    if !occursin(r"[eE]", token)
        exponent = findlast(c -> c in ('+', '-'), token)
        if exponent !== nothing && exponent != firstindex(token)
            token = token[firstindex(token):prevind(token, exponent)] * "E" * token[exponent:end]
        end
    end
    value = parse(Float64, token)
    isfinite(value) || throw(ArgumentError("nonfinite ENDF numeric field"))
    value
end

function endf_fields(line::AbstractString)
    isascii(line) && ncodeunits(line) >= 66 || throw(ArgumentError("short or non-ASCII ENDF record"))
    ntuple(i -> endf_number(line[11i-10:11i]), 6)
end

"""Extract one material's MF/MT section, refusing ambiguity and truncation."""
function read_endf_section(io::IO, mf::Int, mt::Int)
    lines = String[]
    material = nothing
    finished = false
    for line in eachline(io)
        ncodeunits(line) >= 75 && isascii(line) ||
            throw(ArgumentError("short or non-ASCII ENDF record"))
        row_material = parse(Int, strip(line[67:70]))
        row_mf = parse(Int, strip(line[71:72]))
        row_mt = parse(Int, strip(line[73:75]))
        if row_mf == mf && row_mt == mt
            finished && throw(ArgumentError("multiple matching ENDF sections"))
            material === nothing && (material = row_material)
            row_material == material || throw(ArgumentError("multiple matching ENDF materials"))
            push!(lines, line)
        elseif !isempty(lines) && !finished
            row_material == material && row_mf == mf && row_mt == 0 ||
                throw(ArgumentError("ENDF section has no SEND record"))
            finished = true
        end
    end
    isempty(lines) && throw(ArgumentError("ENDF MF=$mf MT=$mt section is absent"))
    finished || throw(ArgumentError("truncated ENDF section"))
    lines
end

function read_endf_section(path::AbstractString, mf::Int, mt::Int)
    open(io -> read_endf_section(io, mf, mt), path)
end

function endf_values(lines, first_line, count)
    count >= 0 || throw(ArgumentError("negative ENDF value count"))
    nlines = cld(count, 6)
    first_line + nlines - 1 <= length(lines) || throw(ArgumentError("truncated ENDF array"))
    values = Float64[]
    sizehint!(values, count)
    for i in first_line:first_line+nlines-1
        append!(values, endf_fields(lines[i])[1:min(6, count - length(values))])
    end
    values, first_line + nlines
end

"""Read a neutron MF=3 reaction without treating its table as processed data.

`mass_difference_Q_eV` and `reaction_Q_eV` are separate: the latter can
exclude excitation energy. Neither quantity is a neutron threshold energy.
"""
function read_endf_reaction(path::AbstractString, mt::Int)
    lines = read_endf_section(path, 3, mt)
    length(lines) >= 4 || throw(ArgumentError("truncated MF=3 reaction"))
    head = endf_fields(first(lines))
    qm, qi, _, breakup, nr, np = endf_fields(lines[2])
    regions, next = endf_values(lines, 3, 2Int(nr))
    points, next = endf_values(lines, next, 2Int(np))
    next == length(lines) + 1 || throw(ArgumentError("unexpected trailing MF=3 data"))
    table = ENDFTabulation(points[1:2:end], points[2:2:end], regions[1:2:end], regions[2:2:end])
    all(>=(0), table.y) || throw(ArgumentError("negative evaluated cross section"))
    (; za=Int(head[1]), atomic_weight_ratio=head[2], mt,
       mass_difference_Q_eV=qm, reaction_Q_eV=qi, breakup_flag=Int(breakup),
       cross_section_barn=table, processing="raw_evaluated_MF3_not_resonance_reconstructed")
end

"""Evaluate within the tabulated support, choosing the right side of a jump."""
function (table::ENDFTabulation)(x::Real)
    value = Float64(x)
    isfinite(value) && first(table.x) <= value <= last(table.x) ||
        throw(DomainError(x, "requested point is outside the ENDF support"))
    i = searchsortedlast(table.x, value)
    (i == length(table.x) || table.x[i] == value) && return table.y[i]
    x0, x1 = table.x[i], table.x[i+1]
    y0, y1 = table.y[i], table.y[i+1]
    law = table.interpolation[searchsortedfirst(table.breakpoints, i + 1)]
    law == 1 && return y0
    fraction = law in (3, 5) ? log(value/x0)/log(x1/x0) : (value-x0)/(x1-x0)
    law in (4, 5) ? exp(log(y0) + fraction*log(y1/y0)) : y0 + fraction*(y1-y0)
end

"""Load hash-bound evaluated sections; these are inputs, not a transport library."""
function load_evaluated_reactions(directory=joinpath(@__DIR__, "data"))
    manifest = TOML.parsefile(joinpath(directory, "evaluated_sections.toml"))
    manifest["schema"] == "l5_endfb8_selected_evaluated_sections_v1" ||
        throw(ArgumentError("unrecognized evaluated-section manifest"))
    records = map(manifest["sections"]) do row
        name = row["file"]
        name == basename(name) && !isabspath(name) && name ∉ (".", "..") ||
            throw(ArgumentError("evaluated-section file must be a relative basename"))
        path = joinpath(directory, name)
        bytes2hex(sha256(read(path))) == row["sha256"] ||
            throw(ArgumentError("evaluated-section hash mismatch: $name"))
        row["mf"] == 3 || throw(ArgumentError("expected an MF=3 reaction"))
        read_endf_reaction(path, row["mt"])
    end
    identifiers = [(row.za, row.mt) for row in records]
    allunique(identifiers) || throw(ArgumentError("duplicate evaluated reaction"))
    Dict(identifiers .=> records)
end

function endf_decay_daughter(za::Int, mode::Real)
    z, a = divrem(za, 1000)
    # RTYP decimal digits denote successive emissions, not a fractional mode.
    digits = split(string(Float64(mode)), '.')
    first_mode = parse(Int, first(digits))
    sequence = [first_mode]
    if length(digits) == 2
        append!(sequence, parse.(Int, string.(collect(rstrip(last(digits), '0')))))
    end
    for step in sequence
        if step == 1
            z += 1
        elseif step == 2
            z -= 1
        elseif step == 3
            nothing
        elseif step == 4
            z -= 2
            a -= 4
        elseif step == 5
            a -= 1
        elseif step == 7
            z -= 1
            a -= 1
        else
            throw(ArgumentError("decay mode $mode requires an explicit product distribution"))
        end
    end
    0 < z <= a || throw(ArgumentError("invalid residual nuclide in decay mode $mode"))
    1000z + a
end

"""Read MF=8/MT=457 half-lives, average recoverable energy and residual daughters.

The first three mean-energy components are electron, electromagnetic and heavy
particle radiation; their sum excludes neutrinos. It is an emitted heat source,
not a claim that the radiation deposits in the parent material. No unknown
(-1) energy value or incomplete branching ratio is replaced by zero.
"""
function read_endf_decay(path::AbstractString)
    lines = read_endf_section(path, 8, 457)
    head = endf_fields(first(lines))
    za, state, stable = Int(head[1]), Int(head[4]), Int(head[5])
    stable in (0, 1) || throw(ArgumentError("invalid ENDF stability flag"))
    length(lines) >= 5 || throw(ArgumentError("truncated ENDF decay data"))
    half_life, half_error, _, _, energy_count, _ = endf_fields(lines[2])
    energy_count in (6, 34) || throw(ArgumentError("unsupported ENDF decay energy record"))
    energy, next = endf_values(lines, 3, Int(energy_count))
    _, _, _, _, count, modes = endf_fields(lines[next])
    count == 6modes || stable == 1 || throw(ArgumentError("inconsistent decay branch count"))
    branches, next = endf_values(lines, next + 1, Int(count))
    if stable == 1
        half_life == half_error == modes == 0 && all(iszero, energy) ||
            throw(ArgumentError("nonzero decay data for a stable nuclide"))
    else
        half_life >= 0 && half_error >= 0 && modes >= 1 ||
            throw(ArgumentError("invalid radioactive half-life or branch count"))
    end
    all(>=(0), energy[1:6]) || throw(ArgumentError("unknown or invalid average decay heat data"))
    daughters = map(1:Int(modes)) do i
        mode, residual_state, q, qerror, fraction, error = branches[6i-5:6i]
        q >= 0 && qerror >= 0 && fraction > 0 && error >= 0 && residual_state >= 0 ||
            throw(ArgumentError("invalid ENDF decay branch"))
        (; za=endf_decay_daughter(za, mode), state=Int(residual_state), mode,
           fraction, fraction_uncertainty=error, Q_eV=q, Q_uncertainty_eV=qerror)
    end
    branch_sum = sum(row -> row.fraction, daughters; init=0.0)
    stable == 1 || abs(branch_sum - 1) <= 5e-7 ||
        throw(ArgumentError("incomplete evaluated decay branching: sum=$branch_sum"))
    (; za, state, atomic_weight_ratio=head[2], stable=stable == 1,
       half_life_s=stable == 1 ? Inf : (half_life > 0 ? half_life : nothing),
       half_life_known=stable == 1 || half_life > 0, half_life_uncertainty_s=half_error,
       recoverable_energy_eV=sum(energy[1:2:5]),
       electromagnetic_energy_eV=energy[3], light_particle_energy_eV=energy[1],
       heavy_particle_energy_eV=energy[5], mean_energy_uncertainties_eV=energy[2:2:6],
       daughters, evaluated_branch_sum=branch_sum,
       branch_probability_normalization=stable == 1 ? 1.0 : inv(branch_sum))
end

"""Load the supplied decay library with all selected residual daughters present."""
function load_evaluated_decays(directory=joinpath(@__DIR__, "data", "decay"))
    manifest = TOML.parsefile(joinpath(directory, "evaluated_decays.toml"))
    manifest["schema"] == "l5_endfb8_evaluated_decays_v1" ||
        throw(ArgumentError("unrecognized evaluated decay manifest"))
    records = map(manifest["nuclides"]) do row
        name = row["file"]
        name == basename(name) && !isabspath(name) && name ∉ (".", "..") ||
            throw(ArgumentError("decay input file must be a relative basename"))
        path = joinpath(directory, name)
        bytes2hex(sha256(read(path))) == row["sha256"] ||
            throw(ArgumentError("decay input hash mismatch: $name"))
        merge(read_endf_decay(path), (; name=String(row["name"])))
    end
    ids = [(r.za, r.state) for r in records]
    allunique(ids) || throw(ArgumentError("duplicate evaluated decay nuclide"))
    library = Dict(ids .=> records)
    for record in records, daughter in record.daughters
        haskey(library, (daughter.za, daughter.state)) ||
            throw(ArgumentError("missing residual daughter of $(record.name)"))
    end
    library
end

"""Read experimental lower limits without treating them as measured half-lives."""
function load_decay_half_life_limits(path=joinpath(@__DIR__, "data", "decay", "half_life_limits.toml"))
    table = TOML.parsefile(path)
    table["schema"] == "l5_decay_half_life_limits_v1" ||
        throw(ArgumentError("unrecognized half-life limit data"))
    year_s = Float64(table["year_seconds"])
    isfinite(year_s) && year_s > 0 || throw(ArgumentError("invalid year duration"))
    ids = [(Int(row["za"]), Int(row["state"])) for row in table["limits"]]
    allunique(ids) || throw(ArgumentError("duplicate experimental half-life limit"))
    Dict(id => (; half_life_lower_s=Float64(row["half_life_lower_years"])*year_s,
                 confidence_level=Float64(row["confidence_level"]),
                 covered_modes=Float64.(row["covered_modes"]),
                 source=String(table["source_url"]), source_doi=String(table["source_doi"]),
                 source_table=String(table["source_table"]))
         for (id, row) in zip(ids, table["limits"]))
end

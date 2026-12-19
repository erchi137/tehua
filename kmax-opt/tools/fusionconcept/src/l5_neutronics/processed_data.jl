include("metadata_digest.jl")

"""A lossless, hash-bound transcription of a processed nuclear-data file.

Numeric datasets retain column-major dimensions in an IEEE Float64 binary
payload. HDF5 attributes and group paths are plain TOML. The production reader
uses only standard libraries and performs no network access or HDF5 calls.
The original evaluated file, processed file and archive hashes remain part
of the provenance; transcription is not nuclear-data processing.
"""
struct ProcessedNuclearData
    name::String
    metadata::Dict{String,Any}
    attributes::Dict{String,Dict{String,Any}}
    arrays::Dict{String,Any}
end

function read_processed_data(path::AbstractString)
    metadata=TOML.parsefile(path)
    metadata["schema"]=="l5_processed_nuclear_arrays_v1" || error("unsupported processed-data transcription")
    metadata["numeric_format"]=="IEEE754_binary64_little_endian_column_major" ||
        error("unsupported processed-data numeric format")
    payload=metadata["payload_file"]
    basename(payload)==payload && !isabspath(payload) && payload ∉ (".","..") || error("unsafe payload name")
    file=joinpath(dirname(path),payload)
    bytes2hex(open(sha256,file))==metadata["payload_sha256"] || error("processed-data payload hash mismatch")
    for key in ("source_processed_sha256","source_archive_sha256")
        occursin(r"^[0-9a-f]{64}$",metadata[key]) || error("invalid processed-data provenance digest")
    end
    metadata["particle"] in ("neutron","photon") || error("unsupported incident particle")
    if metadata["particle"]=="neutron"
        occursin(r"^[0-9a-f]{64}$",metadata["source_evaluated_sha256"]) || error("invalid evaluated-data digest")
    end
    data=open(file) do io
        filesize(file)%8==0 || error("truncated processed-data payload")
        bits=read!(io,Vector{UInt64}(undef,filesize(file)÷8))
        collect(reinterpret(Float64,ltoh.(bits)))
    end
    all(isfinite,data) || error("nonfinite evaluated numeric data")
    attributes=Dict{String,Dict{String,Any}}();arrays=Dict{String,Any}()
    expected_offset=0
    for node in metadata["nodes"]
        name=node["path"]
        (isempty(name) || all(p->!(p in ("",".","..")),split(name,'/'))) &&
            !occursin('\\',name) && !occursin(':',name) || error("unsafe processed-data path")
        haskey(attributes,name) && error("duplicate processed-data node")
        attributes[name]=get(node,"attributes",Dict{String,Any}())
        node["kind"]=="group" && continue
        node["kind"]=="numeric_dataset" || error("unsupported processed-data node")
        shape=Int[x for x in node["dimensions"]];offset=Int(node["offset"]);count=Int(node["count"])
        all(>=(0),shape) && count>=0 && prod(BigInt.(shape);init=big(1))==count &&
            offset==expected_offset && offset+count<=length(data) ||
            error("invalid or overlapping processed-data dataset extent")
        values=view(data,offset+1:offset+count)
        arrays[name]=isempty(shape) ? only(values) : reshape(values,Tuple(shape))
        expected_offset+=count
    end
    expected_offset==length(data) || error("unclaimed data at end of processed payload")
    ProcessedNuclearData(metadata["name"],metadata,attributes,arrays)
end

const _PROCESSED_LIB_CACHE = Dict{String,Dict{Tuple{Symbol,String},ProcessedNuclearData}}()
const _PROCESSED_LIB_LOCK = ReentrantLock()
const _DEFAULT_PROCESSED_LIBRARY_DIRECTORY=normpath(joinpath(@__DIR__,"data","processed"))
processed_library_directory() = get(ENV,"L5_NEUTRONICS_DATA_DIR",_DEFAULT_PROCESSED_LIBRARY_DIRECTORY)

function _read_processed_library(directory)
    manifest=TOML.parsefile(joinpath(directory,"library.toml"))
    manifest["schema"]=="l5_processed_library_v1" || error("unsupported processed library")
    result=Dict{Tuple{Symbol,String},ProcessedNuclearData}()
    for row in manifest["files"]
        key=(Symbol(row["particle"]),String(row["name"]))
        key[1] in (:neutron,:photon) && !haskey(result,key) || error("invalid library key")
        file=row["metadata_file"]
        file==string(key[1])*"/"*key[2]*".toml" &&
            occursin(r"^[A-Z][a-z]?[0-9]*$",key[2]) || error("unsafe library filename")
        path=joinpath(directory,file)
        _lf_normalized_sha256(path)==row["metadata_sha256"] || error("processed metadata hash mismatch: "*file)
        data=read_processed_data(path)
        data.name==key[2] && data.metadata["particle"]==string(key[1]) || error("library identity mismatch")
        result[key]=data
    end
    result
end

"""Return the validated neutron and photon input tables for read-only use.

Call with `force_reload=true` when replacing the tables at an existing path.
Loading evaluated tables alone does not establish transport applicability.
"""
function load_processed_library(directory=processed_library_directory(); force_reload::Bool=false)
    lock(_PROCESSED_LIB_LOCK) do
        if !force_reload && isabspath(directory)
            cached=get(_PROCESSED_LIB_CACHE,directory,nothing)
            cached===nothing || return cached
        end
        path=abspath(directory)
        if force_reload || !haskey(_PROCESSED_LIB_CACHE, path)
            _PROCESSED_LIB_CACHE[path] = _read_processed_library(path)
        end
        _PROCESSED_LIB_CACHE[path]
    end
end

"""Enumerate direct children without depending on HDF5 iteration order."""
function nuclear_children(data::ProcessedNuclearData,path)
    prefix=path*"/"
    sort!([key for key in keys(data.attributes) if startswith(key,prefix) &&
        !occursin('/',key[length(prefix)+1:end])])
end

function evaluated_mass_release(data::ProcessedNuclearData,mt,attributes)
    mt==5 && return nothing
    q=Float64(attributes["mass_difference_Q_eV"])
    if mt==91 && attributes["breakup_flag"]==23 && iszero(q)
        # The continuum and discrete n+3α channels have identical final masses.
        # Require the continuum reaction Q to agree with a discrete mass Q.
        continuum_q=Float64(attributes["reaction_Q_eV"])
        isfinite(continuum_q) && continuum_q<0 || return nothing
        for level in 51:90
            path=data.name*"/reactions/reaction_"*lpad(string(level),3,'0')
            record=get(data.attributes,path,nothing)
            if record!==nothing && record["breakup_flag"]==23 &&
                    record["mass_difference_Q_eV"]==continuum_q
                return continuum_q
            end
        end
        return nothing
    end
    q
end

"""Read a processed neutron cross section on its original union grid.

The threshold index in OpenMC's file format is zero-based. A threshold
reaction is zero below that index; no resonance background is substituted.
Heating and damage-energy tables retain their documented eV*barn units.
"""
function processed_cross_section(data::ProcessedNuclearData,mt::Integer;temperature="600K")
    key=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0')*"/"*temperature*"/xs"
    haskey(data.arrays,key) || throw(KeyError(key))
    grid=data.arrays[data.name*"/energy/"*temperature]
    values=data.arrays[key]
    offset=Int(data.attributes[key]["threshold_idx"])
    0<=offset<length(grid) && offset+length(values)<=length(grid) || error("invalid processed reaction threshold")
    energies=Float64.(grid[offset+1:offset+length(values)])
    length(energies)>=2 || error("processed reaction needs at least two energy points")
    ENDFTabulation(energies,Float64.(values),[length(energies)],[2])
end

function processed_reaction_ids(data::ProcessedNuclearData)
    [Int(data.attributes[path]["mt"]) for path in nuclear_children(data,data.name*"/reactions")]
end

"""Decode a stored scalar function, preserving its interpolation law."""
function processed_function(data::ProcessedNuclearData,path)
    attributes=data.attributes[path];values=data.arrays[path]
    kind=attributes["type"]
    if kind=="Tabulated1D"
        ndims(values)==2 && size(values,1)==2 || error("invalid tabulated function dimensions")
        return ENDFTabulation(values[1,:],values[2,:],attributes["breakpoints"],attributes["interpolation"])
    elseif kind=="Polynomial"
        ndims(values)==1 && !isempty(values) || error("invalid polynomial coefficients")
        return let coefficients=collect(values)
            x->evalpoly(Float64(x),coefficients)
        end
    elseif kind=="constant"
        values isa Real || error("invalid constant function")
        return x->values
    end
    throw(ArgumentError("unsupported processed function: "*kind))
end

"""Photon cross sections retain the library's logarithmic interpolation.

Zero values below an interaction threshold stay zero. A missing interaction
is an error, rather than an unreported zero. Duplicate edge energies retain
the right-hand limit through ENDFTabulation's usual convention.
"""
function processed_photon_cross_section(data::ProcessedNuclearData,interaction::Symbol)
    data.metadata["particle"]=="photon" || throw(ArgumentError("photon data required"))
    interaction in (:coherent,:incoherent,:photoelectric,:pair_production_electron,
        :pair_production_nuclear) || throw(ArgumentError("unknown photon interaction"))
    x=Float64.(data.arrays[data.name*"/energy"])
    y=Float64.(data.arrays[data.name*"/"*string(interaction)*"/xs"])
    length(x)==length(y) && all(>=(0),y) || error("invalid photon cross section")
    ends=collect(2:length(x))
    laws=[y[i]>0 && y[i+1]>0 ? 5 : 2 for i in 1:length(x)-1]
    ENDFTabulation(x,y,ends,laws)
end

"""Exact flat-lethargy collapse of a piecewise-linear processed cross section.

This supplies an explicitly stated infinite-dilution reference weighting,
not a self-shielded reactor spectrum. The transport integration must retain
the group-weighting uncertainty or use the continuous-energy tables.
"""
function lethargy_group_cross_sections(table::ENDFTabulation,edges)
    bounds=Float64.(edges)
    length(bounds)>=2 && all(>(0),bounds) && all(>(0),diff(bounds)) &&
        last(bounds)<=last(table.x) || throw(ArgumentError("invalid multigroup energy boundaries"))
    all(==(2),table.interpolation) || throw(ArgumentError("group collapse requires the processed linear-linear grid"))
    result=zeros(length(bounds)-1)
    for g in eachindex(result)
        lower,upper=bounds[g:g+1]
        upper<=first(table.x) && continue
        start=max(lower,first(table.x))
        points=[start;table.x[searchsortedlast(table.x,start)+1:searchsortedfirst(table.x,upper)-1];upper]
        integral=0.0
        for (a,b) in zip(points,points[2:end])
            a==b && continue
            i=searchsortedlast(table.x,a)
            dx=table.x[i+1]-table.x[i];dy=table.y[i+1]-table.y[i]
            # Use the left limit at b when a table has a discontinuity.
            ya=muladd((a-table.x[i])/dx,dy,table.y[i])
            yb=muladd((b-table.x[i])/dx,dy,table.y[i])
            ratio=(b-a)/a
            logarithm=log1p(ratio)
            # Stable even for very narrow resonance intervals: the direct
            # slope/intercept form subtracts two large nearly equal terms.
            linear_weight=ratio<1e-3 ? ratio*(0.5+ratio*(-1/3+ratio*(0.25+ratio*(-0.2+ratio/6)))) :
                1-logarithm/ratio
            integral+=ya*logarithm+(yb-ya)*linear_weight
        end
        result[g]=integral/log(upper/lower)
    end
    result
end

const NEUTRON_GROUP_EDGES_EV = [1e-5,1e-4,1e-3,1e-2,0.0253,0.1,0.5,1.,10.,100.,1e3,
    1e4,1e5,2e5,4e5,6e5,8e5,1e6,1.5e6,2e6,2.5e6,2.82e6,3e6,4e6,5e6,6e6,7e6,
    8e6,9e6,10e6,11e6,12e6,13e6,14e6,14.1e6,14.2e6,15e6]
const PHOTON_GROUP_EDGES_EV = [1e4,2e4,4e4,7e4,1e5,2e5,4e5,7e5,1e6,2e6,3e6,
    4e6,6e6,8e6,10e6,12e6,16e6,20e6,30e6]

"""Reference neutron groups and reaction Q values, with explicit weighting.

The source peak lies on a dedicated boundary. Heating and damage tables
remain in eV*barn; MT=444 is not a displacement count until a material's
displacement energy and damage model are supplied. Non-redundant collision
channels are kept separately from response functions. Continuous tables
are retained in the library for transport and group-error comparisons.
"""
function neutron_reference_groups(data::ProcessedNuclearData;edges=NEUTRON_GROUP_EDGES_EV)
    data.metadata["particle"]=="neutron" || throw(ArgumentError("neutron data required"))
    reactions=Dict{Int,Any}()
    for mt in processed_reaction_ids(data)
        path=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0')
        attributes=data.attributes[path]
        xs=processed_cross_section(data,mt)
        # Reactions above the chosen energy domain are explicitly zero in
        # these groups; the continuous library still retains their data.
        collapsed=first(xs.x)>=last(edges) ? zeros(length(edges)-1) :
            lethargy_group_cross_sections(xs,edges)
        reactions[mt]=(;cross_section=collapsed,
            units=mt in (301,444,901) ? "eV*barn" : "barn",
            redundant=attributes["redundant"]!=0,
            reaction_Q_eV=Float64(attributes["Q_value"]),
            mass_difference_Q_eV=get(attributes,"mass_difference_Q_eV",nothing),
            breakup_flag=get(attributes,"breakup_flag",nothing))
    end
    (;edges_eV=Float64.(edges),temperature_K=600.0,
        weighting="flat lethargy, infinite dilution; not reactor self-shielding",reactions)
end

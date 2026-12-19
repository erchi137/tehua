"""Evaluated unresolved-resonance probability tables, without smoothing.

The heating column is a conditional heating number. NJOY PURR normalizes
factor tables by the total factor and smooth KERMA; ACER converts only
absolute heating numbers to MeV. OpenMC's ACE importer multiplies both
forms by 1e6. Consequently factor-table heat must first be divided by 1e6.
The original arrays remain unchanged.

Source definitions: NJOY2016 src/purr.f90 and src/acefc.f90;
openmc-dev/openmc openmc/data/urr.py. The bundled provenance fixes the data
version independently of these implementation references.
"""
struct UnresolvedResonanceTable
    energy_eV::Vector{Float64}
    values::Array{Float64,3}
    interpolation::Int
    multiply_smooth::Bool
    inelastic_mt::Int
    absorption_mt::Int
end

function UnresolvedResonanceTable(data::ProcessedNuclearData;temperature="600K")
    path=data.name*"/urr/"*temperature
    haskey(data.arrays,path*"/energy") || return nothing
    energies=Float64.(data.arrays[path*"/energy"])
    values=Array{Float64,3}(data.arrays[path*"/table"])
    attributes=data.attributes[path]
    law=Int(attributes["interpolation"])
    length(energies)>=2 && all(>(0),energies) && all(>(0),diff(energies)) &&
        size(values,1)==length(energies) && size(values,2)==6 && size(values,3)>=2 &&
        law in (2,5) || throw(ArgumentError("invalid unresolved-resonance table"))
    all(isfinite,values) && all(>=(0),values[:,2:5,:]) ||
        throw(ArgumentError("invalid unresolved-resonance cross section"))
    for row in axes(values,1)
        cdf=view(values,row,1,:)
        first(cdf)>=0 && all(>=(0),diff(cdf)) && last(cdf)==1 ||
            throw(ArgumentError("invalid unresolved-resonance cumulative probability"))
    end
    # This library contains structural/breeding nuclides, not a fissile model.
    Bool(attributes["multiply_smooth"]) || all(iszero,values[:,4,:]) ||
        throw(ArgumentError("fissile URR kernels are not supported"))
    UnresolvedResonanceTable(energies,values,law,Bool(attributes["multiply_smooth"]),
        Int(attributes["inelastic"]),Int(attributes["absorption"]))
end

function unresolved_resonance_sample(table::UnresolvedResonanceTable,E,quantile;
    smooth_total_b,smooth_elastic_b,smooth_capture_b,smooth_heating_eV_b)
    first(table.energy_eV)<=E<=last(table.energy_eV) && 0<=quantile<1 ||
        throw(ArgumentError("URR energy or probability outside table support"))
    smooth_total_b>0 && smooth_elastic_b>=0 && smooth_capture_b>=0 &&
        all(isfinite,(smooth_total_b,smooth_elastic_b,smooth_capture_b,smooth_heating_eV_b)) ||
        throw(ArgumentError("invalid smooth URR reference"))
    i=min(searchsortedlast(table.energy_eV,E),length(table.energy_eV)-1)
    lo=searchsortedlast(view(table.values,i,1,:),quantile)+1
    hi=searchsortedlast(view(table.values,i+1,1,:),quantile)+1
    f=table.interpolation==2 ? (E-table.energy_eV[i])/(table.energy_eV[i+1]-table.energy_eV[i]) :
        log(E/table.energy_eV[i])/log(table.energy_eV[i+1]/table.energy_eV[i])
    function interpolate(column)
        a,b=table.values[i,column,lo],table.values[i+1,column,hi]
        f==0 && return a
        f==1 && return b
        table.interpolation==2 && return muladd(f,b-a,a)
        a==0 || b==0 ? 0. : (a>0 && b>0 ? exp(muladd(f,log(b)-log(a),log(a))) :
            throw(ArgumentError("logarithmic URR interpolation requires nonnegative values")))
    end
    total,elastic,capture,heat=interpolate(2),interpolate(3),interpolate(5),interpolate(6)
    if table.multiply_smooth
        total*=smooth_total_b
        elastic*=smooth_elastic_b
        capture*=smooth_capture_b
        heat=heat/1e6*smooth_heating_eV_b/smooth_total_b
    end
    # H is a response cross section. The collision estimator is H divided
    # by the sampler's sum of partial cross sections, which need not equal
    # the independently tabulated total after interpolation/normalization.
    (;elastic_b=elastic,capture_b=capture,table_total_b=total,
        heating_cross_section_eV_b=total*heat,heating_number_eV=heat,
        lower_bin=lo,upper_bin=hi,quantile=Float64(quantile))
end

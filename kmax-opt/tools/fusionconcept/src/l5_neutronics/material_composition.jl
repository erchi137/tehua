const MATERIAL_NEUTRON_MASS_KG = 1.67492750056e-27
# 2022 CODATA, https://physics.nist.gov/cuu/Constants/Table/allascii.txt

isotope_element(name)=replace(String(name),r"[0-9].*$"=>"")

"""Convert declared mass density and elemental mass fractions to isotope densities.

Natural abundances are explicit representative atomic fractions, not a
replacement of a whole element by its dominant isotope. An unavailable
isotope is an error. Enrichment overrides the complete atomic composition
of an element; neither missing isotopes nor nonunit fractions are rescaled.
Atomic masses use the evaluated target atomic-weight ratios in the same
nuclear library as transport. Density is the caller's physical input.

`isotope_fraction_directions[p][element][isotope]` differentiates atomic
fractions at fixed elemental mass fractions and fixed total mass density.
The isotope-mass change is included in the number-density derivative.
"""
function isotope_number_densities(library;density_kg_m3,element_mass_fractions,
    isotope_atom_fractions=Dict(),isotope_fraction_directions=Dict(),
    abundance_file=joinpath(@__DIR__,"data","natural_isotopes.toml"))
    isfinite(density_kg_m3) && density_kg_m3>0 || throw(ArgumentError("positive material mass density required"))
    elements=sort!(String.(collect(keys(element_mass_fractions))))
    !isempty(elements) && all(e->occursin(r"^[A-Z][a-z]?$",e),elements) &&
        all(e->isfinite(element_mass_fractions[e])&&element_mass_fractions[e]>0,elements) &&
        isapprox(sum(values(element_mass_fractions)),1.;rtol=0,atol=1e-12) ||
        throw(ArgumentError("explicit positive elemental mass fractions must sum to one"))
    all(e->e in elements,keys(isotope_atom_fractions)) || throw(ArgumentError("enrichment for an absent element"))
    metadata=TOML.parsefile(abundance_file)
    metadata["schema"]=="l5_natural_isotope_composition_v1" || error("unknown isotope abundance schema")
    natural=metadata["atomic_fractions"]
    composition=Dict{String,Float64}();masses=Dict{String,Float64}()
    atom_fractions=Dict{String,Dict{String,Float64}}();mean_mass=Dict{String,Float64}()
    for element in elements
        fractions=haskey(isotope_atom_fractions,element) ? isotope_atom_fractions[element] :
            Dict(n=>x for (n,x) in natural if isotope_element(n)==element)
        !isempty(fractions) && all(n->isotope_element(n)==element,keys(fractions)) &&
            all(x->isfinite(x)&&x>0,values(fractions)) &&
            isapprox(sum(values(fractions)),1.;rtol=0,atol=1e-12) ||
            throw(ArgumentError("complete positive isotope fractions must sum to one for "*element))
        names=sort!(String.(collect(keys(fractions))))
        for name in names
            haskey(library,(:neutron,name)) || throw(ArgumentError("missing evaluated isotope "*name))
            data=library[(:neutron,name)]
            ratio=Float64(data.attributes[data.name]["atomic_weight_ratio"])
            isfinite(ratio)&&ratio>0 || error("invalid evaluated atomic mass")
            masses[name]=ratio*MATERIAL_NEUTRON_MASS_KG
        end
        average=sum(fractions[n]*masses[n] for n in names)
        mean_mass[element]=average
        atom_fractions[element]=Dict(n=>Float64(fractions[n]) for n in names)
        for name in names
            composition[name]=density_kg_m3*element_mass_fractions[element]*fractions[name]/average
        end
    end
    directions=Dict{String,Dict{String,Float64}}()
    for (parameter,by_element) in isotope_fraction_directions
        all(e->e in elements,keys(by_element)) || throw(ArgumentError("composition derivative for an absent element"))
        derivative=Dict(n=>0. for n in keys(composition))
        for (element,delta) in by_element
            fractions=atom_fractions[element]
            all(n->haskey(fractions,n),keys(delta)) && all(isfinite,values(delta)) &&
                abs(sum(values(delta)))<=1e-12*max(1.,sum(abs,values(delta))) ||
                throw(ArgumentError("isotope derivative must preserve total atomic fraction on common support"))
            dm=sum(value*masses[n] for (n,value) in delta)
            average=mean_mass[element]
            for (n,x) in fractions
                derivative[n]=density_kg_m3*element_mass_fractions[element]/average*
                    (get(delta,n,0.)-x*dm/average)
            end
        end
        directions[String(parameter)]=derivative
    end
    reconstructed=sum(composition[n]*masses[n] for n in sort!(collect(keys(composition))))
    isapprox(reconstructed,density_kg_m3;rtol=1e-12,atol=0) || error("material mass accounting failed")
    (;number_density_m3=composition,number_density_directions=directions,
        density_kg_m3=Float64(density_kg_m3),element_mass_fractions=Dict(String(e)=>Float64(w) for (e,w) in element_mass_fractions),
        isotope_atom_fractions=atom_fractions,atomic_mass_kg=masses,
        mass_relative_defect=abs(reconstructed-density_kg_m3)/density_kg_m3,
        natural_abundance_sha256=bytes2hex(open(sha256,abundance_file)),
        isotope_data_sha256=Dict(n=>library[(:neutron,n)].metadata["source_evaluated_sha256"] for n in keys(composition)))
end

"""Homogenize explicitly specified volume fractions, preserving isotope inventory.

This is a declared material-mixture approximation. Resolved pebbles, gaps
or flow channels should instead use separate geometric regions. Fraction
derivatives include both varying mixture fractions and constituent isotope
directions; no absent isotope is introduced by a derivative alone.
"""
function mix_isotope_compositions(components,volume_fractions;fraction_directions=Dict())
    length(components)==length(volume_fractions)>0 &&
        all(x->isfinite(x)&&x>0,volume_fractions) &&
        isapprox(sum(volume_fractions),1.;rtol=0,atol=1e-12) ||
        throw(ArgumentError("positive material volume fractions must sum to one"))
    names=sort!(unique(vcat([collect(keys(c.number_density_m3)) for c in components]...)))
    parameters=sort!(unique(vcat(String.(collect(keys(fraction_directions))),
        [collect(keys(c.number_density_directions)) for c in components]...)))
    density=Dict(n=>sum(volume_fractions[i]*get(components[i].number_density_m3,n,0.) for i in eachindex(components)) for n in names)
    directions=Dict{String,Dict{String,Float64}}()
    for p in parameters
        df=get(fraction_directions,p,zeros(length(components)))
        length(df)==length(components) && all(isfinite,df) &&
            abs(sum(df))<=1e-12*max(1.,sum(abs,df)) || throw(ArgumentError("mixture direction must preserve volume"))
        directions[p]=Dict(n=>sum(df[i]*get(components[i].number_density_m3,n,0.)+
            volume_fractions[i]*get(get(components[i].number_density_directions,p,Dict()),n,0.)
            for i in eachindex(components)) for n in names)
    end
    (;number_density_m3=density,number_density_directions=directions,
        density_kg_m3=sum(volume_fractions[i]*components[i].density_kg_m3 for i in eachindex(components)),
        homogenization="specified constituent volume fractions; microstructure is unresolved")
end

function material_from_composition(name,composition,library;displacement_threshold_eV,temperature_K=600.)
    thresholds=Dict(n=>Float64(displacement_threshold_eV[isotope_element(n)]) for n in keys(composition.number_density_m3))
    TransportMaterial(name,composition.number_density_m3,library;temperature_K,displacement_threshold_eV=thresholds,
        number_density_directions=composition.number_density_directions)
end

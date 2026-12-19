"""Check each kinetic operator against the actual participating face types."""
function _native_kinetic_boundary_match(number::HyperOperator,momentum::HyperOperator,kinetic::HyperOperator;
                                        thermal::Union{Nothing,HyperOperator}=nothing)
    participants=thermal===nothing ? (number,momentum,kinetic) : (number,momentum,thermal,kinetic)
    for key in ("boundary_faces","periodic_pairs")
        all(op->get(op.metadata,key,nothing)==get(momentum.metadata,key,nothing),participants) ||
            throw(ArgumentError("kinetic equations do not use the same faces and periodic pairs"))
    end
    n=get(number.metadata,"boundary_kinds",nothing);m=get(momentum.metadata,"boundary_kinds",nothing)
    n isa AbstractVector && m isa AbstractVector && length(n)==length(m) ||
        throw(ArgumentError("actual kinetic boundary kinds are unavailable"))
    get(kinetic.metadata,"number_boundary_kinds",get(kinetic.metadata,"boundary_kinds",nothing))==n &&
        get(kinetic.metadata,"momentum_boundary_kinds",get(kinetic.metadata,"boundary_kinds",nothing))==m ||
        throw(ArgumentError("kinetic operator does not use each actual equation's boundary kinds"))
    t=thermal===nothing ? m : get(thermal.metadata,"boundary_kinds",nothing)
    t isa AbstractVector && length(t)==length(n) || throw(ArgumentError("actual thermal boundary kinds are unavailable"))
    for (a,b,c) in zip(n,m,t)
        all(x->String(x) in ("wall","open","periodic"),(a,b,c)) &&
            ((String(a)=="periodic")==(String(b)=="periodic")==(String(c)=="periodic")) ||
            throw(ArgumentError("actual periodic kinetic faces do not match"))
    end
    nothing
end

"""Verify the actual connected finite-volume kinetic mixing and heat transfer.

This compares each internal and periodic number/momentum face flux with the
actual two solved residuals and the connected ion heat source. The kinetic
inventory, external faces and material momentum remain separate obligations.
"""
function native_kinetic_mixing_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=1e-10)
    records=Dict{String,Any}();issues=String[]
    source(id,port)=begin
        edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
        length(edges)==1 || throw(ArgumentError("kinetic mixing input connection is ambiguous"));only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    for (id,op) in candidate.operators
        spec=get(op.metadata,"native_kinetic_mixing_exchange",nothing);spec===nothing && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            spec isa AbstractDict && all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("particle_equation","momentum_equation","thermal_equation","thermal_port","basis")) ||
                throw(ArgumentError("kinetic mixing declaration is incomplete"))
            op.kind==:ast && op.root!==nothing && op.ast[op.root].op==:spatial_kinetic_mixing_heat ||
                throw(ArgumentError("kinetic mixing is not an actual physical primitive"))
            np=String(spec["particle_equation"]);mp=String(spec["momentum_equation"]);ep=String(spec["thermal_equation"])
            ne=candidate.operators[np];me=candidate.operators[mp];ee=candidate.operators[ep]
            all(e->e.kind==:equation && e.ast[e.root].op==:spatial_balance,(ne,me,ee)) ||
                throw(ArgumentError("kinetic mixing requires actual spatial equations"))
            for (owner,port,kport) in ((np,"field","number"),(mp,"momentum","momentum"),
                (mp,"coordinates","coordinates"),(mp,"connectivity","connectivity"),(mp,"velocity","velocity"),
                (mp,"mesh_velocity","mesh_velocity"),(np,"diffusivity","number_diffusion"),(mp,"diffusivity","momentum_diffusion"),
                (np,"boundary","boundary_number"),(mp,"boundary","boundary_momentum"))
                same(source(owner,port),source(id,kport)) || throw(ArgumentError("kinetic mixing does not consume the actual equation inputs"))
            end
            for port in ("coordinates","connectivity","velocity","mesh_velocity")
                same(source(np,port),source(mp,port)) && same(source(ep,port),source(mp,port)) ||
                    throw(ArgumentError("kinetic mixing equations use different geometry or velocity"))
            end
            vref=source(mp,"velocity");vop=candidate.operators[vref.operator]
            vop.kind==:ast && vop.root!==nothing && vop.ast[vop.root].op==:matter_velocity ||
                throw(ArgumentError("kinetic mixing velocity must come from the actual matter-velocity primitive"))
            vargs=vop.ast[vop.root].args
            length(vargs)==3 && all(x->startswith(String(x),"\$"),vargs) || throw(ArgumentError("matter-velocity operands must be connected"))
            same(source(vop.id,String(vargs[1])[2:end]),source(id,"number")) &&
                same(source(vop.id,String(vargs[2])[2:end]),source(id,"momentum")) &&
                same(source(vop.id,String(vargs[3])[2:end]),source(id,"ion_mass")) ||
                throw(ArgumentError("kinetic mixing does not use the actual density, momentum and mass of the velocity"))
            _native_kinetic_boundary_match(ne,me,op;thermal=ee)
            thermal=source(ep,String(spec["thermal_port"]))
            thermal.operator==id && thermal.port=="value" || throw(ArgumentError("kinetic mixing heat is not connected to ion energy"))
            eleaves=equation_source_leaves(candidate,ee,String(ee.ast[ee.root].args[8]))
            match=filter(l->l.kind==:port && l.source_operator==id && l.source_port=="value" && l.coefficient==1.0,eleaves)
            length(match)==1 || throw(ArgumentError("kinetic mixing is not one actual positive heat source"))
            worst=0.0;nonzero=false
            for sample in samples[2:end]
                nt=sample.equation_traces[np];mt=sample.equation_traces[mp];kt=sample.operator_traces[id]
                nk=String(ne.root);mk=String(me.root);kk=String(op.root)
                nf=Float64.(vec(nt[nk*".face_flux_integrals"]));mf=Matrix{Float64}(mt[mk*".face_flux_integrals"])
                kn=Float64.(vec(kt[kk*".face_number_flux_per_s"]));km=Matrix{Float64}(kt[kk*".face_momentum_flux_N"])
                nbr=Int.(vec(nt[nk*".face_neighbor"]));nbr==Int.(vec(mt[mk*".face_neighbor"])) || throw(ArgumentError("kinetic face neighbors differ"))
                pairs=kt[kk*".periodic_face_pairs"];periodic=Set(Int(x) for pair in pairs for x in pair)
                faces=[f for f in eachindex(nbr) if nbr[f]!=0 || f in periodic]
                length(nf)==length(kn)==length(nbr) && size(mf)==size(km) && size(mf,2)==length(nbr) ||
                    throw(DimensionMismatch("kinetic mixing face trace shapes differ"))
                for f in faces
                    for (a,b) in ((nf[f],kn[f]),(view(mf,:,f),view(km,:,f)))
                        av=a isa Number ? [Float64(a)] : Float64.(a);bv=b isa Number ? [Float64(b)] : Float64.(b)
                        for j in eachindex(av)
                            rel=abs(av[j]-bv[j])/max(abs(av[j]),abs(bv[j]),1e-300)
                            rel<=tolerance || throw(ArgumentError("reconstructed kinetic flux differs from an actual solved face"));worst=max(worst,rel)
                        end
                    end
                end
                heat=Float64.(vec(kt[kk*".integrated_mixing_heat_W"]));vol=Float64.(vec(nt[nk*".cell_measures"]))
                owner=Int.(vec(nt[nk*".face_owner"]));periodic_neighbor=Dict{Int,Int}();second=Set{Int}()
                for pair in pairs
                    length(pair)==2 || throw(ArgumentError("kinetic periodic face pair is invalid"))
                    periodic_neighbor[Int(pair[1])]=owner[Int(pair[2])];push!(second,Int(pair[2]))
                end
                vleaf=(kind=:port,source_operator=vref.operator,source_port=vref.port,coefficient=1.0)
                velocity=sample_source_matrix(candidate,vop,sample,vleaf,size(mf,1),length(vol),parse_si_unit("m/s"))
                massref=source(id,"ion_mass");massop=candidate.operators[massref.operator]
                mleaf=(kind=:port,source_operator=massref.operator,source_port=massref.port,coefficient=1.0)
                mass=only(vec(sample_source_matrix(candidate,massop,sample,mleaf,1,1,parse_si_unit("kg"))))
                actual_face_heat=Float64.(vec(kt[kk*".face_mixing_power_W"]));expected_cells=zeros(length(vol))
                for f in faces
                    f in second && continue
                    a=owner[f];b=nbr[f]!=0 ? nbr[f] : get(periodic_neighbor,f,0)
                    1<=a<=length(vol) && 1<=b<=length(vol) || throw(ArgumentError("kinetic face owners are invalid"))
                    ua=view(velocity,:,a);ub=view(velocity,:,b)
                    expected=dot(ua-ub,view(mf,:,f))-0.5mass*(dot(ua,ua)-dot(ub,ub))*nf[f]
                    rel=abs(expected-actual_face_heat[f])/max(abs(expected),abs(actual_face_heat[f]),1e-300)
                    rel<=tolerance || throw(ArgumentError("kinetic mixing power differs from actual momentum and particle flux work"));worst=max(worst,rel)
                    expected_cells[a]+=expected/2;expected_cells[b]+=expected/2
                end
                boundary_faces=[f for f in eachindex(nbr) if nbr[f]==0 && !(f in periodic)]
                physical_face=Float64.(vec(kt[kk*".face_kinetic_power_out_W"]))
                boundary_heat=Float64.(vec(kt[kk*".face_boundary_mixing_power_W"]))
                for f in boundary_faces
                    for (a,b) in ((nf[f],kn[f]),(view(mf,:,f),view(km,:,f)))
                        av=a isa Number ? [Float64(a)] : Float64.(a);bv=b isa Number ? [Float64(b)] : Float64.(b)
                        for j in eachindex(av)
                            rel=abs(av[j]-bv[j])/max(abs(av[j]),abs(bv[j]),1e-300)
                            rel<=tolerance || throw(ArgumentError("boundary mixing flux differs from the actual solved residual"));worst=max(worst,rel)
                        end
                    end
                    a=owner[f];ua=view(velocity,:,a)
                    kinetic_out=dot(ua,view(mf,:,f))-0.5mass*dot(ua,ua)*nf[f]
                    expected=kinetic_out-physical_face[f]
                    abs(expected-boundary_heat[f])<=tolerance*max(abs(kinetic_out),abs(physical_face[f]),abs(boundary_heat[f]),1e-300) ||
                        throw(ArgumentError("boundary kinetic flux and mixing heat do not reconstruct the actual flux work"))
                    expected>=-tolerance*max(abs(kinetic_out),abs(physical_face[f]),1e-300) || throw(ArgumentError("boundary mixing heat is negative"))
                    expected_cells[a]+=expected
                end
                leaf=(kind=:port,source_operator=id,source_port="value",coefficient=1.0)
                actual=vec(sample_source_matrix(candidate,op,sample,leaf,1,length(vol),parse_si_unit("W/m^3")))
                length(heat)==length(vol)==length(actual) || throw(DimensionMismatch("kinetic mixing heat cells differ"))
                for i in eachindex(vol)
                    expected=actual[i]*vol[i];rel=abs(expected-heat[i])/max(abs(expected),abs(heat[i]),1e-300)
                    rel<=tolerance || throw(ArgumentError("connected thermal source differs from actual mixing heat"));worst=max(worst,rel)
                    rel=abs(expected_cells[i]-heat[i])/max(abs(expected_cells[i]),abs(heat[i]),1e-300)
                    rel<=tolerance || throw(ArgumentError("kinetic loss does not match connected cell heating"));worst=max(worst,rel)
                    nonzero |= !iszero(heat[i])
                end
            end
            merge!(record,Dict("status"=>"computed","particle_equation"=>np,"momentum_equation"=>mp,
                "thermal_equation"=>ep,"maximum_relative_difference"=>worst,"nonzero_actual_heat"=>nonzero,"basis"=>String(spec["basis"])))
            if get(ne.metadata,"boundary_kinds",nothing)!=get(me.metadata,"boundary_kinds",nothing)
                record["mixed_boundary_exchange_basis"]="actual kinetic flux work is treated as a mechanical boundary exchange"
                record["additional_mixed_boundary_dissipation"]="unknown"
            end
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "exchanges"=>records,"issues"=>issues,"scope"=>"actual internal finite-volume kinetic mixing and connected heat only")
end

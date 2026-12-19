const SHELL_MECHANISM_MEMBERS=("stores","parameters","computed_processes","conserved_processes","boundaries")

shell_region_start(semantic)=map(k->length(semantic[k])+1,SHELL_MECHANISM_MEMBERS)

function shell_region_members(semantic,start)
    Dict(key=>[row["id"] for row in semantic[key][i:end]]
        for (key,i) in zip(SHELL_MECHANISM_MEMBERS,start))
end

function shell_mechanism_declarations(semantic,regions)
    tagged=Dict(key=>Set(id for (_,_,members) in regions for id in members[key])
        for key in SHELL_MECHANISM_MEMBERS)
    core=Dict(key=>[row["id"] for row in semantic[key] if row["id"] ∉ tagged[key]]
        for key in SHELL_MECHANISM_MEMBERS)
    declarations=Dict{String,Any}[]
    rows=[semantic["computed_processes"];semantic["conserved_processes"]]
    for (id,basis,members) in [("plasma_core","Thermal, particle, drive and radial balances on the represented shells",core); regions]
        active=Set([members["computed_processes"];members["conserved_processes"]])
        isempty(active) && continue
        own=Dict("store"=>Set(members["stores"]),"rate"=>Set(members["stores"]),
            "temperature"=>Set(members["stores"]),"parameter"=>Set(members["parameters"]),
            "process"=>Set(members["computed_processes"]))
        owns(ref)=ref!="time" && begin
            kind,source=split(ref,':';limit=2)
            source in own[kind]
        end
        inputs=Dict{String,String}[]
        effects=Dict{String,String}[]
        outputs=Dict{String,String}[]
        boundary_ports=Dict{String,String}[]
        attached_boundaries=Set(members["boundaries"])
        for row in rows
            pid=row["id"]
            if pid in active
                for (port,ref) in row["inputs"]
                    owns(ref) || push!(inputs,Dict("process"=>pid,"port"=>port,"role"=>ref))
                end
                bid=get(row,"boundary_id","")
                if !isempty(bid)
                    push!(attached_boundaries,bid)
                    push!(boundary_ports,Dict("process"=>pid,"boundary"=>bid,"role"=>pid*":"*bid))
                end
                for term in get(row,"contributions",[])
                    store=term["store"]
                    store in own["store"] && continue
                    role=join((row["balance_kind"],store,sign(term["coefficient"])),":")
                    push!(effects,Dict("process"=>pid,"store"=>store,"role"=>role))
                end
            else
                for (port,ref) in row["inputs"]
                    owns(ref) && push!(outputs,Dict("source"=>ref,"process"=>pid,"port"=>port,"role"=>ref))
                end
                for term in get(row,"contributions",[])
                    store=term["store"]
                    store in own["store"] || continue
                    push!(outputs,Dict("source"=>"store:"*store,"process"=>pid,"port"=>"contribution:"*store,
                        "role"=>join((row["balance_kind"],store,sign(term["coefficient"])),":")))
                end
            end
        end
        # Reserved observations are consumers even when no residual reads
        # their value. Preserve their public roles through a graph edit.
        observations=get(get(semantic,"physical_task",Dict()),"physical_observations",Dict())
        observed=Set{String}()
        for row in values(observations)
            ref=get(row,"source","")
            !isempty(ref) && occursin(':',ref) && owns(ref) && push!(observed,ref)
            haskey(row,"cell_integral_parameter") || continue
            measure="parameter:"*row["cell_integral_parameter"]
            owns(measure) && push!(observed,measure)
        end
        for ref in sort!(collect(observed))
            push!(outputs,Dict("source"=>ref,"role"=>ref))
        end
        declaration=Dict{String,Any}("id"=>id,"basis"=>basis,"input_ports"=>inputs,"effect_ports"=>effects,
            "output_ports"=>outputs,"boundary_ports"=>boundary_ports)
        merge!(declaration,members)
        declaration["boundaries"]=sort!(collect(attached_boundaries))
        push!(declarations,declaration)
    end
    declarations
end

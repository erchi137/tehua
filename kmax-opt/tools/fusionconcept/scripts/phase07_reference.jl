# Narrow continuous-sheet reference task; invoked only through scripts/run.jl.
function phase07_reference_dispatch(args)
    length(args)==9 || error("usage: --phase07-reference GRAPH --run-dir DIR --reference-tol N --energy-order N")
    args[3]=="--run-dir" && args[5]=="--reference-tol" && args[7]=="--energy-order" ||
        error("invalid phase07 reference options")
    # trailing explicit Python executable avoids inventing a backend router.
    args[9] != "" || error("missing python executable")
    graphpath=abspath(args[2]); out=abspath(args[4]); tol=parse(Float64,args[6]); order=parse(Int,args[8]); py=args[9]
    ispath(out) && !isempty(readdir(out)) && error("output directory is not empty")
    mkpath(out)
    candidate=load_candidate(graphpath)
    op=candidate.operators
    coords=Float64.(op["mesh_position"].outputs["value"].value)
    conn=round.(Int,op["space_data"].outputs["connectivity"].value)
    mesh=FusionConceptStage01.simplex_geometry(coords,conn)
    pi=op["physical_inputs"]
    spec=pi.metadata["semantic_mesh_identity_context"]["surface_spec"]
    Float64(pi.outputs["wire_radius"].value)==0.025 || error("reference core mismatch")
    Int(spec["periodic_axis_component"])==3 && Int(spec["harmonic_number"])==1 || error("unsupported source")
    length(spec["cross_section_vertex_ids"])==3 || error("expected triangular cross-section")
    xsec=Int.(spec["cross_section_vertex_ids"])
    pairmap=Dict(Int(p[1])=>Int(p[2]) for p in spec["periodic_vertex_pairs"])
    for i in xsec
        delta=coords[:,pairmap[i]]-coords[:,i]
        isapprox(delta,[0.,0.,Float64(spec["periodic_length_m"])];rtol=1e-10,atol=1e-12) || error("non-prismatic periodic surface")
    end
    core=FusionConceptStage01.Physics.em_plasma_source_core_radius(mesh)
    rows(m)=[collect(row) for row in eachrow(m)]
    task=Dict("coordinates"=>rows(coords),"connectivity"=>rows(conn),"edge_vertices"=>rows(mesh.edge_vertices),
      "cell_centers"=>rows(mesh.cell_centers),"cell_volumes"=>mesh.cell_measures,
      "axis"=>3,"period_m"=>Float64(spec["periodic_length_m"]),"wire_radius_m"=>0.025,
      "plasma_core_m"=>core,"cross_section_vertex_ids"=>xsec,"reference_input_graph"=>graphpath,
      "quadrature_abs_tolerance_normalized"=>tol,"kernel_energy_order"=>order,
      "boundary"=>"free space; image_layers=0","current_normalization_A"=>100.0)
    taskpath=joinpath(out,"task.toml")
    open(taskpath,"w") do io; TOML.print(io,task); end
    script=joinpath(@__DIR__,"phase07_sheet_reference.py")
    cmd=`$py -u $script --input $taskpath --output $out --tol $tol --energy-order $order`
    run(cmd)
    e=TOML.parsefile(joinpath(out,"edge.toml")); m=TOML.parsefile(joinpath(out,"mutual.toml")); s=TOML.parsefile(joinpath(out,"self.toml"))
    edges=Float64.(e["estimate"]); errs=Float64.(e["error"])
    all(isfinite,edges) && all(isfinite,errs) || error("nonfinite edge integral")
    curl=FusionConceptStage01.Physics.em_curl_edge_potential(mesh,1e-5 .* edges,zeros(length(edges)))
    # Propagate individual edge error bounds through the same linear discrete curl.
    nf=length(curl.coil_face_flux_per_amp); nc=length(mesh.cell_measures)
    fluxerr=zeros(nf); Berr=zeros(3,nc)
    for k in eachindex(edges)
        unit=zeros(length(edges)); unit[k]=1e-5*errs[k]
        c=FusionConceptStage01.Physics.em_curl_edge_potential(mesh,unit,zeros(length(edges)))
        fluxerr .+= abs.(c.coil_face_flux_per_amp)./1e-5
        Berr .+= abs.(c.coil_field_per_amp)./1e-5
    end
    self=only(Float64.(s["estimate"])); self>0 || error("nonpositive continuous source self energy")
    result=Dict("status"=>"computed_pending_tightened_comparison",
      "edge_A_at_100A_over_flux0"=>edges,"edge_error_over_flux0"=>errs,
      "face_flux_at_100A_over_flux0"=>curl.coil_face_flux_per_amp./1e-5,
      "face_flux_error_bound_over_flux0"=>fluxerr,
      "cell_B_at_100A_over_B0"=>rows(curl.coil_field_per_amp./1e-5),
      "cell_B_error_bound_over_B0"=>rows(Berr),
      "mutual_basis_over_W0"=>Float64.(m["estimate"]),"mutual_error_over_W0"=>Float64.(m["error"]),
      "self_energy_at_100A_over_W0"=>self,"self_error_over_W0"=>only(Float64.(s["error"])),
      "max_abs_divergence_T_m"=>maximum(abs,curl.coil_discrete_divergence_per_amp),
      "mutual_reciprocity"=>"same symmetric Green tensor used for coil-cell exchange and reverse linkage",
      "field_energy_counting"=>"separate all-space self and mutual; mesh B2 is not added",
      "tol"=>tol,"energy_order"=>order)
    open(joinpath(out,"reference.toml"),"w") do io; TOML.print(io,result); end
    println("reference written: ",joinpath(out,"reference.toml"))
end

function phase07_audit_dispatch(args)
    length(args)==4 || error("usage: --phase07-audit REFERENCE_DIR OUTPUT_DIR PYTHON")
    taskpath=abspath(joinpath(args[2],"task.toml")); task=TOML.parsefile(taskpath)
    out=abspath(args[3]); mkpath(out)
    cases=Dict{String,Any}[]
    for (d,x,ai,aj) in [([0.0,0.0,0.0],[1.0,0.2,-0.3],0.025,0.025),
                        ([0.19,-0.08,0.37],[0.4,-0.7,0.2],Float64(task["plasma_core_m"]),0.025),
                        ([-0.72,0.11,0.04],[-0.2,0.3,1.0],0.025,Float64(task["plasma_core_m"]))]
        K,_=FusionConceptStage01.Physics.em_field_energy_kernel(d,ai,aj;quadrature_order=96)
        push!(cases,Dict("d"=>d,"x"=>x,"ai"=>ai,"aj"=>aj,"expected"=>K*x))
    end
    oracle=joinpath(out,"kernel_oracle.toml")
    open(oracle,"w") do io; TOML.print(io,Dict("cases"=>cases)); end
    script=joinpath(@__DIR__,"phase07_sheet_reference.py");py=args[4]
    run(`$py -u $script --input $taskpath --output $out --tol 0.0001 --energy-order 96 --audit-oracle $oracle`)
end

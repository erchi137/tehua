using SHA

function merge_semantic_interface_overlay!(raw, bytes, path)
    isempty(path) && return raw
    overlay=TOML.parsefile(path)
    declarations = intersect(keys(overlay), ("mechanism_subgraphs", "component_catalog"))
    !isempty(declarations) && length(overlay)==length(declarations)+1 &&
        get(overlay,"input_sha256",nothing)==bytes2hex(sha256(bytes)) ||
        throw(ArgumentError("mechanism interface overlay does not match the frozen input"))
    sem = raw["semantic"]
    for section in declarations
        rows = overlay[section]
        rows isa AbstractVector && all(row->row isa AbstractDict, rows) ||
            throw(ArgumentError("expected an array of $section declarations"))
        ids = [get(row,"id",nothing) for row in [get(sem,section,Any[]); rows]]
        all(id->id isa AbstractString && !isempty(strip(id)), ids) && allunique(ids) ||
            throw(ArgumentError("missing or duplicate id in $section overlay"))
    end
    for section in declarations
        append!(get!(sem,section,Any[]),overlay[section])
    end
    raw
end

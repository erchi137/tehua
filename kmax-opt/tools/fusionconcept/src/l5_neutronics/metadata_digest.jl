"""Normalize CRLF pairs in TOML bytes, preserving standalone CRs."""
function _normalize_crlf!(bytes::Vector{UInt8})
    source = 1
    destination = 1
    while source < length(bytes)
        if bytes[source] == 0x0d && bytes[source + 1] == 0x0a
            source += 1
        end
        bytes[destination] = bytes[source]
        source += 1
        destination += 1
    end
    if source == length(bytes)
        bytes[destination] = bytes[source]
        destination += 1
    end
    resize!(bytes, destination - 1)
end

_lf_normalized_sha256(path::AbstractString) = bytes2hex(sha256(_normalize_crlf!(read(path))))

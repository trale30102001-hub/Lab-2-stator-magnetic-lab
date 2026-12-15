"""Read the real numeric vectors/character arrays in AKIP uncompressed little-endian MAT-v5 files.

This intentionally small adapter rejects compressed, complex, sparse, struct and v7.3
files. It is not a general MAT implementation. Keep the originals unchanged.
"""
function read_lab_mat(path)
    result = Dict{String,Any}()
    open(path, "r") do io
        header = read(io, 128)
        length(header) == 128 || error("Truncated MAT header: $path")
        String(header[127:128]) == "IM" || error("Expected little-endian MAT-v5: $path")
        while !eof(io)
            typ, bytes = read_mat_element(io)
            typ == 15 && error(
                "Compressed MAT: export uncompressed MAT-v5 or adapt the importer with MAT.jl"
            )
            typ == 14 || error("Expected MAT matrix element, got type $typ")
            buffer = IOBuffer(bytes)
            _, flags = read_mat_element(buffer)
            f = reinterpret(UInt32, flags)
            length(f) >= 2 || error("Invalid MAT flags")
            f[1] & 0x0800 == 0 || error("Complex arrays are unsupported")
            cls = Int(f[1] & 0xff)
            cls in (4, 6, 7) || error("Expected char, double or single array; MATLAB class=$cls")
            _, shape_bytes = read_mat_element(buffer)
            shape = Int.(reinterpret(Int32, shape_bytes))
            _, name_bytes = read_mat_element(buffer)
            key = strip(replace(String(name_bytes), '\0' => ""))
            haskey(result, key) && error("Duplicate MAT key $key")
            dt, payload = read_mat_element(buffer)
            if cls == 4
                value = if dt in (1, 2, 16)
                    String(payload)
                elseif dt == 4
                    String(Char.(reinterpret(UInt16, payload)))
                else
                    error("Unsupported MAT character type $dt")
                end
                result[key] = strip(replace(value, '\0' => ""))
            else
                count(>(1), shape) <= 1 || error("Expected vector for $key, got dimensions $shape")
                values = if dt == 9
                    Float64.(reinterpret(Float64, payload))
                elseif dt == 7
                    Float64.(reinterpret(Float32, payload))
                else
                    error("Expected float32/float64 data for $key")
                end
                length(values) == prod(shape) || error("MAT size mismatch for $key")
                result[key] = values
            end
        end
    end
    return result
end

function read_mat_element(io)
    word = read(io, UInt32)
    small_size = Int(word >> 16)
    if small_size > 0
        small_size <= 4 || error("Invalid small MAT element")
        return Int(word & 0xffff), read(io, 4)[1:small_size]
    end
    size = Int(read(io, UInt32))
    payload = read(io, size)
    length(payload) == size || error("Truncated MAT payload")
    padding = mod(-size, 8)
    length(read(io, padding)) == padding || error("Truncated MAT padding")
    return Int(word), payload
end

# Minimal writer used only to generate explicitly synthetic teaching data.
function write_mat_element(io, typ, bytes)
    write(io, UInt32(typ), UInt32(length(bytes)), bytes)
    return write(io, zeros(UInt8, mod(-length(bytes), 8)))
end
function write_lab_mat(path, data::AbstractDict)
    open(path, "w") do io
        label = "MATLAB 5.0 MAT-file; synthetic teaching data; stator-magnetic-lab"
        write(io, rpad(label, 116), zeros(UInt8, 8), UInt8[0, 1], "IM")
        for key in sort(collect(keys(data)))
            value = data[key]
            text = value isa AbstractString
            bytes = IOBuffer()
            write_mat_element(bytes, 6, reinterpret(UInt8, UInt32[text ? 4 : 6, 0]))
            n = text ? length(value) : length(value)
            write_mat_element(bytes, 5, reinterpret(UInt8, Int32[n, 1]))
            write_mat_element(bytes, 1, Vector{UInt8}(codeunits(key)))
            if text
                write_mat_element(bytes, 4, reinterpret(UInt8, UInt16.(collect(value))))
            else
                write_mat_element(bytes, 9, reinterpret(UInt8, Float64.(value)))
            end
            write_mat_element(io, 14, take!(bytes))
        end
    end
end

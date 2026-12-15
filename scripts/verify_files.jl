# Package integrity only; this does not certify scientific validity.
using SHA
function main()
    root = dirname(@__DIR__)
    checked = 0
    for line in readlines(joinpath(root, "SHA256SUMS"))
        isempty(strip(line)) && continue
        expected, relative = split(line, "  "; limit=2)
        parts = split(relative, '/')
        ".." in parts && error("Invalid checksum path")
        file = joinpath(root, parts...)
        isfile(file) || error("Missing file: $relative")
        actual = bytes2hex(sha256(read(file)))
        actual == expected || error("Checksum changed: $relative")
        checked += 1
    end
    return println(
        "Integrity verified for $checked packaged files. This is not a physical-model acceptance test.",
    )
end
main()

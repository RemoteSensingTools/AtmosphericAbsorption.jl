"""
    CachedFiles

How downloads enter the cache, which several processes may use at the same time.
"""
module CachedFiles

export install_file

"""
    install_file(writer, path)

Let `writer(partial)` write a file in a temporary directory beside `path`, then move it to `path`
in one step. Other processes see the previous file or the complete new one, and a download that
fails leaves `path` as it was. Returns what `writer` returns.
"""
function install_file(writer, path::AbstractString)
    return mktempdir(dirname(path)) do staging
        partial = joinpath(staging, basename(path))
        result = writer(partial)
        Base.Filesystem.rename(partial, path)
        return result
    end
end

end # module

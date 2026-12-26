using AtmosphericAbsorption.LineLists: download_records, line_list
using Sockets
using Test

# Oxygen records of 160 characters, as in a `.par` file.
par_records(wavenumbers, remark = "") = join(rpad(" 71 $ν $remark", 160) * "\n" for ν in wavenumbers)

"""Serve `body` once from this computer, announcing `announced` bytes, and return the URL."""
function serve_once(body; announced, status = "200 OK")
    port, server = listenany(ip"127.0.0.1", 8000)
    @async begin
        client = accept(server)
        while !isempty(readline(client)) end           # the request
        write(client, "HTTP/1.1 $status\r\nContent-Length: $announced\r\nConnection: close\r\n\r\n", body)
        close(client)
        close(server)
    end
    return "http://127.0.0.1:$port"
end

@testset "Cached HITRAN line lists" begin
    root = mktempdir()
    # A cache of version 0.2.2 or earlier, whose files may be incomplete, is not used.
    write(joinpath(mkpath(joinpath(root, "HITRAN2024")), "O2.par"), par_records(12885))
    write(joinpath(root, "HITRAN2024", "O2.meta.toml"), "molecule = \"O2\"\nnumin = 0\nnumax = 150000\n")
    downloads = Ref(0)
    nrecords = 1000                                     # more than a reader holds in its buffer
    function o2(numin, numax; edition = "HITRAN2024", options...)
        line_list(root, "O2", edition, numin, numax; extension = ".par", options...) do partial
            downloads[] += 1
            write(partial, par_records(range(numin, numax; length = nrecords), "download $(downloads[])"))
            return (; source = "test")
        end
    end

    @testset "A download never changes a file that is being read" begin
        a_band = o2(12885, 13030.0)
        @test basename(a_band) == "O2_HITRAN2024_12885-13030.par"
        content = read(a_band, String)
        b_band = o2(13100, 13265.5)
        @test basename(b_band) == "O2_HITRAN2024_13100-13265.5.par"
        @test read(a_band, String) == content
        # Windows does not replace an open file; there the second download is an error.
        Sys.iswindows() || open(a_band) do reader
            first_line = readline(reader; keep = true)
            @test o2(12885, 13030; force = true) == a_band
            @test first_line * read(reader, String) == content
            @test read(a_band, String) != content
        end
    end

    @testset "A cached file is reused if it covers the range and is intact" begin
        downloads[] = 0
        a_band = o2(12885, 13030)
        @test o2(12900, 13000) == a_band
        @test downloads[] == 0
        @test o2(12800, 13000) != a_band
        @test o2(12900, 13000) == a_band                # the narrowest of two that cover it
        @test downloads[] == 1
        write(a_band, par_records(12885))
        @test (@test_logs (:warn, r"was changed") o2(12885, 13030)) == a_band
        @test countlines(a_band) == nrecords
        @test downloads[] == 2
        other_edition = @test_logs (:warn, r"serves HITRAN2024") o2(12885, 13030; edition = "HITRAN2020")
        @test basename(other_edition) == "O2_HITRAN2020_12885-13030.par"
    end

    @testset "An incomplete download is refused" begin
        records = par_records(13000:13009)
        # hitran.org counts two bytes per line break and sends one.
        announced = sizeof(records) + 10
        fetch(body; options...) = line_list(root, "O2", "HITRAN2024", 1, 2; extension = ".par", force = true) do partial
            download_records(serve_once(body; announced, options...), partial, "O2")
            return (;)
        end
        path = fetch(records)
        @test read(path, String) == records
        half_a_record = sizeof(records) ÷ 2 + 80
        for received in (161 * 9, half_a_record, 0)
            @test_throws "incomplete" fetch(records[1:received])
        end
        @test_throws "HTTP 403" fetch("too many requests"; status = "403 Forbidden")
        @test read(path, String) == records             # the file from before is still there
        @test isempty(filter(isdir, readdir(dirname(path); join = true)))

        page = "<html>" * "x"^200
        @test_throws "no valid line data" download_records(serve_once(page; announced = sizeof(page)), tempname(), "O2")
    end
end

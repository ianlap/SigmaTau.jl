# test/io/read.jl — read_phase and read_frequency parsing, headers, and error paths.

@testset "read_phase / read_frequency" begin

    @testset "basic 2-column TSV round-trip" begin
        Random.seed!(20260510)
        N = 256
        t = collect(0.0:N-1)
        x = randn(N)
        mktempdir() do dir
            path = joinpath(dir, "phase.tsv")
            open(path, "w") do io
                for i in 1:N
                    println(io, t[i], '\t', x[i])
                end
            end

            pd = read_phase(path)
            @test length(pd.x) == N
            @test pd.x ≈ x
            @test pd.tau0 ≈ 1.0          # inferred from time column
        end
    end

    @testset "scaling and explicit tau0 (no time column)" begin
        N = 64
        x = randn(N)
        mktempdir() do dir
            path = joinpath(dir, "phase_only.txt")
            open(path, "w") do io
                for i in 1:N
                    println(io, x[i])
                end
            end

            pd = read_phase(path; time_col=0, value_col=1, tau0=0.1, scaling=1e-9)
            @test pd.tau0 == 0.1
            @test pd.x ≈ x .* 1e-9
        end
    end

    @testset "detrend kwarg removes a planted ramp" begin
        N = 1024
        ramp = 1e-3 .* (0:N-1)
        x = randn(N) .+ ramp
        mktempdir() do dir
            path = joinpath(dir, "trended.tsv")
            open(path, "w") do io
                for i in 1:N
                    println(io, i - 1, '\t', x[i])
                end
            end

            pd = read_phase(path; detrend=:linear)
            @test abs(sum(pd.x) / N) < 1e-12              # zero mean
            ns    = collect(0:N-1)
            sx    = sum(ns)
            sxx   = sum(abs2, ns)
            sy    = sum(pd.x)
            sxy   = sum(ns .* pd.x)
            slope = (N * sxy - sx * sy) / (N * sxx - sx * sx)
            @test abs(slope) < 1e-15                      # zero residual slope
        end
    end

    @testset "fillgaps without a time column fills the NaN readings" begin
        mktempdir() do dir
            path = joinpath(dir, "y.txt")
            write(path, join([1:4; NaN; 6:16; NaN; 18:32] .* 1e-12, "\n"))
            fd = read_frequency(path; tau0=1.0, fillgaps=true)
            @test length(fd) == 32 && all(isfinite, fd.y)
            @test fd.y[[1:4; 6:16; 18:32]] == [1:4; 6:16; 18:32] .* 1e-12
            @test count(isnan, read_frequency(path; tau0=1.0).y) == 2
        end
    end

    @testset "invalid value_col errors" begin
        mktempdir() do dir
            path = joinpath(dir, "p.tsv")
            open(path, "w") do io
                println(io, "0\t1.0")
                println(io, "1\t2.0")
            end
            @test_throws ArgumentError read_phase(path; value_col=5)
        end
    end

    @testset "read_frequency returns FrequencyData" begin
        Random.seed!(20260510)
        N = 128
        y = randn(N) .* 1e-9
        mktempdir() do dir
            path = joinpath(dir, "freq.csv")
            open(path, "w") do io
                for i in 1:N
                    println(io, i - 1, ',', y[i])
                end
            end
            fd = read_frequency(path)
            @test fd isa FrequencyData
            @test fd.y ≈ y
            @test fd.tau0 ≈ 1.0
        end
    end

    @testset "column parser: whitespace, blank lines, header, errors" begin
        mktempdir() do dir
            # Mixed spaces/tabs, a blank line, CRLF endings, a skipped text header.
            path = joinpath(dir, "p.dat")
            write(path, "time phase\r\n0   1.0e-9\r\n\r\n1\t\t2.0e-9\r\n2 3.0e-9\r\n")
            p = read_phase(path; header=1)
            @test p isa PhaseData{Float64}
            @test p.x == [1.0e-9, 2.0e-9, 3.0e-9]
            @test p.tau0 == 1.0

            # Steps that fit no grid: τ₀ is their median, (2 + 3) / 2, and the
            # samples stay in file order.
            path = joinpath(dir, "even.csv")
            write(path, "0,1\n2,1\n5,1\n")
            @test read_phase(path).tau0 == 2.5 && length(read_phase(path)) == 3

            # Lines longer than the read buffer, and a last line without "\n".
            path = joinpath(dir, "long.txt")
            write(path, "0 1.0" * " "^(1 << 21) * "\n1 2.0")
            @test read_phase(path).x == [1.0, 2.0]

            # Double-quoted CSV fields.
            path = joinpath(dir, "quoted.csv")
            write(path, "\"0\",\"1.0\"\n\"1\", \"2.0\"\n")
            @test read_phase(path).x == [1.0, 2.0]

            # Ragged rows and non-numeric entries are ArgumentErrors.
            path = joinpath(dir, "ragged.txt")
            write(path, "0 1.0\n1 2.0 3.0\n")
            @test_throws ArgumentError read_phase(path)
            path = joinpath(dir, "text.txt")
            write(path, "0 1.0\n1 abc\n")
            @test_throws ArgumentError read_phase(path)

            # An empty file, a gzip file and a file without τ₀ say so, under
            # the name of the reader called.
            path = joinpath(dir, "empty.txt")
            write(path, "# no data\n")
            @test_throws "read_phase: $path holds no samples" read_phase(path)
            @test_throws "read_data: $path holds no samples" read_data(path)
            path = joinpath(dir, "clock.txt.gz")
            write(path, UInt8[0x1f, 0x8b, 0x08, 0x00])
            @test_throws "read_frequency: $path is compressed with gzip" read_frequency(path)
            @test_throws "detect_format: $path is compressed with gzip" detect_format(path)
            path = joinpath(dir, "bare.txt")
            write(path, "1.0\n2.0\n")
            @test_throws "has no time column and no `# tau0:` header" read_phase(path)

            # A missing timestamp is a NaN sample in its slot.
            path = joinpath(dir, "gap.txt")
            write(path, "0 1.0\n1 2.0\n3 4.0\n")
            @test isequal(read_phase(path).x, [1.0, 2.0, NaN, 4.0])
            @test read_phase(path; fillgaps=true).x[[1, 2, 4]] == [1.0, 2.0, 4.0]
            @test read_phase(path; time_col=0, tau0=1.0, value_col=2).x == [1.0, 2.0, 4.0]

            # One column is the values; the value column is never its own time
            # axis; a blank-separated .csv still splits on blanks.
            path = joinpath(dir, "one.txt")
            write(path, "# phase data, unit: s\n# data interval 2.0 s\n1.0\n2.0\n4.0\n")
            p = read_phase(path)
            @test p.x == [1.0, 2.0, 4.0] && p.tau0 == 2.0
            @test read_phase(path; value_col=1).tau0 == 2.0
            @test read_data(path).x == [1.0, 2.0, 4.0]
            path = joinpath(dir, "blank.csv")
            write(path, "0 1.0\n1 2.0\n2 4.0\n")
            @test read_phase(path).x == [1.0, 2.0, 4.0]

            # '#' lines inside the data are comments.
            path = joinpath(dir, "mid.txt")
            write(path, "0 1.0\n# note\n1 2.0\n  # indented note\n2 3.0\n")
            @test read_phase(path).x == [1.0, 2.0, 3.0]
        end
    end

    @testset "Stable32 header" begin
        mktempdir() do dir
            path = joinpath(dir, "s32.dat")
            write(path, "File: s32.dat\r\nType: Phase\r\nPoints: 3\r\nTau: 2.000000e+00\r\n" *
                        "Multiplier: 1.0\r\n# Header End\r\n1.0e-9\r\n2.0e-9\r\n3.0e-9\r\n")
            p = read_phase(path; time_col=0, value_col=1)
            @test p.x == [1.0e-9, 2.0e-9, 3.0e-9]
            @test p.tau0 == 2.0
            # An explicit header that already covers the block, or stops short
            # of the "# Header End" line, reads the same data.
            @test read_phase(path; time_col=0, value_col=1, header=6).x == p.x
            @test read_phase(path; time_col=0, value_col=1, header=5).x == p.x
            # An explicit tau0 still wins.
            @test read_phase(path; time_col=0, value_col=1, tau0=1.0).tau0 == 1.0
            # The fixture exported by Stable32 reads with no header keyword.
            fx = joinpath(@__DIR__, "..", "fixtures", "validation", "stable32gen.DAT")
            if isfile(fx)
                d = read_phase(fx; time_col=0, value_col=1)
                @test length(d.x) == 8192
                @test d.tau0 == 1.0
            end
        end
    end
end

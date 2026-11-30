using Test
using TOML
using TACOBELL

@testset "TACOBELL.jl" begin

    # Every test gets its own scratch database so runs don't leak between tests
    # or touch the real db/ directory.
    mktempdir() do tmp

        params = RunParameters(
            model="phi4_real", symmetry="Z2", algorithm="BTRG",
            chi=24, K=30, mu0_sq=-0.2, lambda=1.0,
        )

        iters = [
            CFTResults(
                iteration=0, normalization=0.0,
            ),
            CFTResults(
                iteration=20, normalization=0.693,
                central_charge=0.4998,
                sectors=[
                    ScalingDimSector(charge=Dict("n"=>0.0), dims=[0.0, 1.0, 2.0]),
                    ScalingDimSector(charge=Dict("n"=>1.0), dims=[0.125, 1.125]),
                ],
            ),
        ]

        @testset "insert and load" begin
            entry = insert_run!(params, iters; db_path=tmp)
            @test entry.params == params
            @test length(entry.iterations) == 2

            loaded = load_entry(entry.id; db_path=tmp)
            @test loaded.params == params
            @test length(loaded.iterations) == 2
            @test loaded.iterations[2].central_charge ≈ 0.4998
            @test length(loaded.iterations[2].sectors) == 2
        end

        @testset "duplicate protection" begin
            @test_throws ErrorException insert_run!(params, iters; db_path=tmp)
            entry2 = insert_run!(params, iters; db_path=tmp, allow_duplicate=true)
            @test entry2.id != ""
        end

        @testset "query_runs" begin
            hits = query_runs(; db_path=tmp, symmetry="Z2", chi=24)
            @test length(hits) == 2

            hits2 = query_runs(; db_path=tmp, chi=999)
            @test isempty(hits2)

            hits3 = query_runs(params; db_path=tmp)
            @test length(hits3) == 2
        end

        @testset "get_iteration" begin
            entry = query_runs(; db_path=tmp, symmetry="Z2")[1]
            r = get_iteration(entry, 20)
            @test r.central_charge ≈ 0.4998
            @test_throws ErrorException get_iteration(entry, 999)
        end

        @testset "find_closest" begin
            best = find_closest(-0.19, 1.0; db_path=tmp, symmetry="Z2", chi=24)
            @test best !== nothing
            @test best.params.mu0_sq == -0.2

            none = find_closest(0.0, 0.0; db_path=tmp, symmetry="does-not-exist")
            @test none === nothing
        end

        @testset "inspection" begin
            @test "BTRG" in list_algorithms(; db_path=tmp)
            @test "Z2" in list_symmetries(; db_path=tmp)
            # Just check it doesn't error.
            summarize_db(; db_path=tmp)
        end

        @testset "rebuild_index!" begin
            @test rebuild_index!(; db_path=tmp) == 2
            hits = query_runs(; db_path=tmp, symmetry="Z2")
            @test length(hits) == 2
        end

        @testset "generate_catalog" begin
            out = generate_catalog(; db_path=tmp)
            @test isfile(out)
            text = read(out, String)
            @test occursin("BTRG", text)
            @test occursin("2 run(s)", text)
        end

        @testset "pretty-printing" begin
            entry = query_runs(; db_path=tmp, symmetry="Z2")[1]
            # Just check none of these error, and that the one-liners contain
            # the key numbers rather than a raw multi-line struct dump.
            @test occursin("χ=24", sprint(show, entry.params))
            @test occursin("n=1", sprint(show, entry.iterations[2].sectors[2]))
            @test occursin("c=0.4998", sprint(show, entry.iterations[2]))
            @test occursin("2 iters", sprint(show, entry))
        end

        @testset "final_iteration and find_sector" begin
            entry = query_runs(; db_path=tmp, symmetry="Z2")[1]
            @test final_iteration(entry).iteration == 20

            sec = find_sector(final_iteration(entry); n=1)
            @test sec !== nothing
            @test sec.dims == [0.125, 1.125]
            @test find_sector(final_iteration(entry); n=99) === nothing
        end

        @testset "find_sector is symmetry-agnostic" begin
            # Half-integer charges (e.g. O(2)/SU(2) spins) are stored as
            # their real value, not doubled.
            r = CFTResults(iteration=0, normalization=1.0, sectors=[
                ScalingDimSector(charge=Dict("j"=>0.5, "s"=>2.0), dims=[3.0]),
                ScalingDimSector(dims=[0.0]),  # trivial sector: empty charge
            ])
            @test find_sector(r; j=0.5, s=2).dims == [3.0]
            @test find_sector(r).dims == [0.0]  # no keywords = trivial charge
            @test occursin("j=1/2", sprint(show, r.sectors[1]))
        end

        @testset "CFTResults.dims (flattened across sectors)" begin
            r = query_runs(; db_path=tmp, symmetry="Z2")[1].iterations[2]
            # sectors are [n=0 -> [0.0,1.0,2.0]] and [n=1 -> [0.125,1.125]]
            @test r.dims == [0.0, 0.125, 1.0, 1.125, 2.0]
            @test :dims in propertynames(r)

            empty_r = CFTResults(iteration=0, normalization=0.0)
            @test empty_r.dims == Float64[]
        end

        @testset "trajectories and plateau_estimate" begin
            entry = query_runs(; db_path=tmp, symmetry="Z2")[1]
            @test central_charge_trajectory(entry) == [0.4998]

            traj = [1.0, 0.5, 0.501, 0.499, 0.5005, 0.5, 10.0]  # last point "blows up"
            est = plateau_estimate(traj; nwin=3, skipfrac=0.0)
            @test est.value ≈ 0.5 atol=0.01
            @test 7 ∉ est.range   # the blown-up last point must be excluded

            pc = plateau_central_charge(entry; nwin=1, skipfrac=0.0)
            @test pc.value ≈ 0.4998
        end

        @testset "export_csv" begin
            hits = query_runs(; db_path=tmp, symmetry="Z2")
            summary_out = joinpath(tmp, "summary.csv")
            export_csv(hits; out=summary_out)
            @test isfile(summary_out)
            summary_text = read(summary_out, String)
            @test occursin("BTRG", summary_text)
            @test length(readlines(summary_out)) == length(hits) + 1  # + header

            run_out = joinpath(tmp, "run.csv")
            export_csv(hits[1]; out=run_out)
            @test isfile(run_out)
            run_text = read(run_out, String)
            @test "n" in split(readlines(run_out)[1], ",") # charge column named after the real field
            @test occursin("0.125", run_text)
        end

        @testset "export_json (index)" begin
            hits = query_runs(; db_path=tmp, symmetry="Z2")
            json_out = joinpath(tmp, "export.json")
            export_json(hits; out=json_out)
            @test isfile(json_out)
            text = read(json_out, String)

            # No real JSON parser in the stdlib to round-trip against, so
            # check structurally: balanced brackets and the expected content.
            @test count(==('{'), text) == count(==('}'), text)
            @test count(==('['), text) == count(==(']'), text)
            @test occursin("\"model\":\"phi4_real\"", text)
            @test !occursin("NaN", text)     # NaN/missing must serialize as null, not raw NaN
            @test !occursin("sectors", text) # sectors live in the per-run detail file, not the index
        end

        @testset "export_json (per-run detail)" begin
            hits = query_runs(; db_path=tmp, symmetry="Z2")
            detail_out = joinpath(tmp, "detail.json")
            export_json(hits[1]; out=detail_out)
            @test isfile(detail_out)
            text = read(detail_out, String)
            @test count(==('{'), text) == count(==('}'), text)
            @test count(==('['), text) == count(==(']'), text)
            @test occursin("\"n\":1", text)  # Z2 sector charge, from the real field name
            @test occursin("\"iterations\"", text)

            n = export_json_runs(hits; dir=joinpath(tmp, "runs_json"))
            @test n == length(hits)
            @test isfile(joinpath(tmp, "runs_json", hits[1].id * ".json"))
        end
    end

    @testset "ingest_directory! resilience" begin
        # ingest_directory! must not abort a hundred-file batch because one
        # file is unreadable — it should log and keep going. We don't have a
        # real TNRKit .jld2 fixture, so this exercises the error path with
        # deliberately-broken "jld2" files (plain text, not HDF5).
        mktempdir() do datadir
            mktempdir() do dbdir
                write(joinpath(datadir, "broken1.jld2"), "not an hdf5 file")
                write(joinpath(datadir, "broken2.jld2"), "also not an hdf5 file")
                mkpath(joinpath(datadir, "subdir"))
                write(joinpath(datadir, "subdir", "broken3.jld2"), "nope")

                summary = ingest_directory!(datadir;
                    infer_params = _ -> "x",   # simple form: just the model name
                    db_path = dbdir,
                )

                @test summary.total == 3
                @test summary.inserted == 0
                @test summary.failed == 3
                @test summary.skipped == 0
                @test isempty(query_runs(; db_path=dbdir))
            end
        end
    end

    @testset "ingest_directory_old! resilience" begin
        # Same resilience contract as ingest_directory!, but for the
        # pre-TNRKit-v0.5 reader — verified separately since it's a distinct
        # code path (ingest_jld2_old!), not just a different default.
        mktempdir() do datadir
            mktempdir() do dbdir
                write(joinpath(datadir, "old1.jld2"), "not an hdf5 file")
                write(joinpath(datadir, "old2.jld2"), "also not an hdf5 file")

                summary = ingest_directory_old!(datadir;
                    infer_params = _ -> "x",
                    db_path = dbdir,
                )

                @test summary.total == 2
                @test summary.inserted == 0
                @test summary.failed == 2
                @test isempty(query_runs(; db_path=dbdir))
            end
        end
    end

    @testset "displayed central charge is plateau-based, not literal-last" begin
        mktempdir() do tmp
            params = RunParameters(model="m", symmetry="s", algorithm="a",
                                    chi=1, K=1, mu0_sq=0.0, lambda=0.0)
            # Stable around 0.5 for 20 steps (a realistic trajectory length),
            # then blows up on the last two — the displayed value must
            # reflect the plateau (~0.5), not the literal last iteration.
            noise = 0.001 .* [1, -1, 0.5, -0.5, 0.3, -0.3, 0.2, -0.2, 0.1, -0.1,
                               0.4, -0.4, 0.15, -0.15, 0.25, -0.25, 0.05, -0.05, 0.35, -0.35]
            trajectory = vcat(0.5 .+ noise, [50.0, 100.0])
            iters = [
                CFTResults(iteration=i, normalization=1.0, central_charge=c)
                for (i, c) in enumerate(trajectory)
            ]
            entry = insert_run!(params, iters; db_path=tmp)

            @test occursin("c=0.50", sprint(show, entry))

            idx = TACOBELL._load_index(tmp)
            @test idx[1]["central_charge"] ≈ 0.5 atol=0.01

            # the catalog is a per-setup summary now (no per-run c column),
            # but must certainly never show the blown-up values
            catalog = read(generate_catalog(; db_path=tmp), String)
            @test !occursin("100.0", catalog) && !occursin("50.0", catalog)

            summary_out = joinpath(tmp, "summary.csv")
            export_csv([entry]; out=summary_out)
            summary_text = read(summary_out, String)
            csv_cc = parse(Float64, split(readlines(summary_out)[2], ",")[11])  # central_charge column
            @test csv_cc ≈ 0.5 atol=0.01
            @test !occursin("50.0", summary_text) && !occursin("100.0", summary_text)
        end
    end

    @testset "correct_field!" begin
        mktempdir() do tmp
            params = RunParameters(model="phi_complex", symmetry="U(1)", algorithm="LoopTNR",
                                    chi=32, K=10, mu0_sq=-0.5, lambda=0.5)
            iters = [CFTResults(iteration=0, normalization=1.0, central_charge=0.0)]
            e1 = insert_run!(params, iters; db_path=tmp)
            e2 = insert_run!(RunParameters(model="phi4_complex", symmetry="O(2)", algorithm="LoopTNR",
                                            chi=32, K=12, mu0_sq=-0.5, lambda=0.5),
                              iters; db_path=tmp)

            n = correct_field!(:model, "phi_complex", "phi4_complex"; db_path=tmp)
            @test n == 1

            fixed = load_entry(e1.id; db_path=tmp)
            @test fixed.params.model == "phi4_complex"
            @test fixed.params.symmetry == "U(1)"  # untouched fields preserved
            @test fixed.id == e1.id                 # same id, not a new entry

            untouched = load_entry(e2.id; db_path=tmp)
            @test untouched.params.model == "phi4_complex"  # was already correct, unaffected

            @test isempty(query_runs(; db_path=tmp, model="phi_complex"))
            @test length(query_runs(; db_path=tmp, model="phi4_complex")) == 2

            @test_throws ErrorException correct_field!(:chi, 1, 2; db_path=tmp)
        end
    end

    @testset "delete_runs!, and correct_field! refusing to create duplicates" begin
        mktempdir() do tmp
            mk(model, mu) = (RunParameters(model=model, symmetry="O(2)", algorithm="LoopTNR",
                                           chi=8, K=4, mu0_sq=mu, lambda=0.5),
                             [CFTResults(iteration=0, central_charge=1.0,
                                         sectors=[ScalingDimSector(charge=Dict("j"=>0.0, "s"=>0.0), dims=[0.0, 1.0])])])
            # the same runs stored under a misspelled and the correct model name
            insert_runs!([DatabaseEntry(params=p, iterations=it) for (p, it) in (mk("Complex_phi4", -0.1), mk("Complex_phi4", -0.2))]; db_path=tmp)
            good = [insert_run!(mk("phi4_complex", mu)...; db_path=tmp) for mu in (-0.1, -0.3)]

            # renaming would turn the μ₀²=-0.1 pair into duplicates: refuse, change nothing
            err = try correct_field!(:model, "Complex_phi4", "phi4_complex"; db_path=tmp); nothing catch e; e end
            @test err isa ErrorException && occursin("1 run(s)", err.msg) && occursin("delete_runs!", err.msg)
            @test length(query_runs(; db_path=tmp, model="Complex_phi4")) == 2

            # remove the duplicated copy, after which the rename goes through
            dup = query_runs(; db_path=tmp, model="Complex_phi4", mu0_sq=-0.1)
            @test delete_runs!(dup; db_path=tmp) == 1
            @test correct_field!(:model, "Complex_phi4", "phi4_complex"; db_path=tmp) == 1
            @test sort([e.params.mu0_sq for e in query_runs(; db_path=tmp)]) == [-0.3, -0.2, -0.1]
            @test load_entry(good[1].id; db_path=tmp).iterations[1].dims == [0.0, 1.0]   # untouched

            # unknown ids: error, nothing deleted; an emptied shard file is removed
            @test_throws ErrorException delete_runs!(["not-an-id", good[1].id]; db_path=tmp)
            @test length(query_runs(; db_path=tmp)) == 3
            n_shards = length(TACOBELL._shard_files(tmp))
            @test delete_runs!([good[2].id]; db_path=tmp) == 1          # sole run in its shard
            @test length(TACOBELL._shard_files(tmp)) == n_shards - 1
            @test occursin("2 run(s)", read(joinpath(tmp, "CATALOG.md"), String))
            @test delete_runs!(String[]; db_path=tmp) == 0
        end
    end

    # ── reading real TNRKit output (test/fixtures/, see its README) ─────────

    FIX = joinpath(@__DIR__, "fixtures")
    fix(name) = joinpath(FIX, name)

    @testset "ingest_jld2!: current format, no symmetry (Trivial)" begin
        mktempdir() do db
            e = ingest_jld2!(fix("new_format_Trivial.jld2"), "phi4_real"; db_path=db)
            @test e.params == RunParameters(model="phi4_real", symmetry="Trivial", algorithm="LoopTNR",
                                            chi=40, K=30, mu0_sq=-0.72128, lambda=0.5)
            @test e.source_file == "new_format_Trivial.jld2"
            @test e.runtime_s ≈ 5999.662031888962
            @test length(e.iterations) == 26
            @test [r.iteration for r in e.iterations] == 0:25
            @test e.iterations[1].normalization ≈ 1.9510657902281514
            @test e.iterations[1].central_charge ≈ 0.8478958787058295

            # a Trivial label has no fields, so JLD2 drops it from the file
            # entirely: one sector with an empty charge per iteration
            r = e.iterations[10]
            @test length(r.sectors) == 1 && isempty(r.sectors[1].charge)
            @test find_sector(r) !== nothing
            @test r.central_charge ≈ 0.5008922791003199              # Ising c = 1/2
            @test r.dims[1:4] ≈ [0.0, 0.1244573512248749, 0.983638293751842, 1.121785749248908] atol=1e-12
            @test issorted(r.sectors[1].dims)

            # what went in comes back out (dims stored as Float32)
            back = load_entry(e.id; db_path=db)
            @test back.params == e.params
            @test back.iterations[10].dims ≈ r.dims atol=1e-6
            @test plateau_central_charge(back).value ≈ 0.5 atol=1e-3
        end
    end

    @testset "ingest_jld2!: current format, O(2) sectors" begin
        mktempdir() do db
            e = ingest_jld2!(fix("new_format_O2.jld2"), "phi4_complex"; db_path=db)
            @test e.params == RunParameters(model="phi4_complex", symmetry="O(2)", algorithm="LoopTNR",
                                            chi=30, K=14, mu0_sq=-0.02, lambda=0.03)
            @test length(e.iterations) == 26
            @test [length(r.sectors) for r in e.iterations[1:5]] == [33, 26, 21, 17, 15]

            r = e.iterations[5]
            @test r.normalization ≈ 0.7251132368829898
            @test all(Set(keys(s.charge)) == Set(["j", "s"]) for s in r.sectors)
            @test find_sector(r; j=0, s=0).dims[1:3] ≈ [0.0, 0.8195223020799621, 1.507688901878223] atol=1e-12
            @test length(find_sector(r; j=1, s=2).dims) == 25
            @test find_sector(r; j=0.5, s=2) === nothing     # integer charges only in this model
            # every Δ belongs to exactly one sector
            @test length(r.dims) == sum(length(s.dims) for s in r.sectors)
        end
    end

    @testset "ingest_jld2!: TNRKit v0.8 format (inline central charge), Z2" begin
        mktempdir() do db
            e = ingest_jld2!(fix("new_format_v08_Z2.jld2"), "phi4_real"; db_path=db)
            @test e.params == RunParameters(model="phi4_real", symmetry="Z2", algorithm="LoopTNR",
                                            chi=45, K=20, mu0_sq=-0.012801, lambda=0.005)
            @test e.runtime_s ≈ 4328.269828081131
            @test length(e.iterations) == 31
            @test !is_partial(e)                                   # file says completed=true
            r = e.iterations[1]
            @test r.normalization ≈ 2.085074341832016
            @test r.central_charge ≈ 1.071956518981115
            @test e.iterations[5].central_charge ≈ 0.7652665102519453
            @test find_sector(r; n=1).dims[1:3] ≈ [0.04646641706066848, 0.21617980273763987, 0.46029561496237764] atol=1e-12
        end
        # an unfinished run (completed=false) is tagged even without _PARTIAL in its name
        iters = [CFTResults(iteration=0, central_charge=1.0), CFTResults(iteration=1, central_charge=0.9)]
        @test occursin("partial run", TACOBELL._tag_partial(iters, "run.jld2"; completed=false)[end].notes)
        @test isempty(TACOBELL._tag_partial(iters, "run.jld2"; completed=true)[end].notes)
    end

    @testset "ingest_jld2_old!: old format, unsectored sc_dim" begin
        mktempdir() do db
            e = ingest_jld2_old!(fix("old_format_Z2.jld2"), "phi4_real"; symmetry="Z2", algorithm="LoopTNR", db_path=db)
            @test e.params == RunParameters(model="phi4_real", symmetry="Z2", algorithm="LoopTNR",
                                            chi=32, K=40, mu0_sq=-0.9518, lambda=0.7)
            @test e.runtime_s ≈ 6104.0231169
            @test length(e.iterations) == 19
            @test all(r.normalization === missing for r in e.iterations)   # never recorded in old files
            @test e.iterations[end].central_charge ≈ 0.48882018875701727

            # scaling dimensions stored unsectored under "sc_dim" must not be dropped
            r = e.iterations[10]
            @test length(r.sectors) == 1 && isempty(r.sectors[1].charge)
            @test length(r.dims) == 26
            @test r.dims[1:4] ≈ [0.0, 0.12331471422313775, 0.9879542929236166, 1.1237682723758802] atol=1e-12
        end
    end

    @testset "ingest_directory!: real files, then skipped on rerun" begin
        mktempdir() do data
            mktempdir() do db
                cp(fix("new_format_Trivial.jld2"), joinpath(data, "a.jld2"))
                cp(fix("new_format_O2.jld2"), joinpath(mkpath(joinpath(data, "sub")), "b.jld2"))
                model(fp) = occursin("b.jld2", fp) ? "phi4_complex" : "phi4_real"
                s = ingest_directory!(data; infer_params=model, db_path=db)
                @test s == (total=2, inserted=2, skipped=0, failed=0)
                @test only(query_runs(; db_path=db, symmetry="O(2)")).params.model == "phi4_complex"
                @test isfile(joinpath(db, "CATALOG.md"))
                @test ingest_directory!(data; infer_params=model, db_path=db) == (total=2, inserted=0, skipped=2, failed=0)
            end
        end
    end

    @testset "add_data!" begin
        @test TACOBELL._jld2_format(fix("new_format_O2.jld2")) === :new
        @test TACOBELL._jld2_format(fix("old_format_Z2.jld2")) === :old

        # everything from the file: only the model is needed
        mktempdir() do db
            s = add_data!(fix("new_format_O2.jld2"), "phi4_complex"; db_path=db)
            @test s == (total=1, inserted=1, skipped=0, failed=0)
            e = only(query_runs(; db_path=db))
            @test (e.params.symmetry, e.params.algorithm, e.params.chi) == ("O(2)", "LoopTNR", 30)
            @test add_data!(fix("new_format_O2.jld2"), "phi4_complex"; db_path=db).skipped == 1

            # a model name the database doesn't know yet is flagged (likely a misspelling)
            @test_logs (:warn, r"\"Complex_phi4\" is new to this database \(existing: phi4_complex\)") match_mode=:any add_data!(
                fix("new_format_O2.jld2"), "Complex_phi4"; db_path=db)
        end

        # a folder mixing both layouts and models; keywords fill in what old files lack
        mktempdir() do data
            mktempdir() do db
                for f in ("new_format_Trivial.jld2", "old_format_Z2.jld2")
                    cp(fix(f), joinpath(data, f))
                end
                write(joinpath(data, "broken.jld2"), "not an hdf5 file")
                write(joinpath(data, "notes.txt"), "ignored: wrong extension")

                # the old file records neither symmetry (no labelled sectors to
                # infer it from) nor algorithm: stop with an explanation, but
                # keep the runs read before it
                err = try
                    add_data!(data, "phi4_real"; db_path=db); nothing
                catch e
                    e
                end
                @test err isa MissingParameterError
                @test occursin("symmetry", sprint(showerror, err))
                @test length(query_runs(; db_path=db)) == 1      # new_format_Trivial, read first

                @test_throws MissingParameterError add_data!(fix("old_format_Z2.jld2"), "phi4_real";
                                                             symmetry="Z2", db_path=db)  # still no algorithm

                s = add_data!(fix("old_format_Z2.jld2"), "phi4_real"; symmetry="Z2", algorithm="LoopTNR", db_path=db)
                @test s.inserted == 1
                old = only(query_runs(; db_path=db, symmetry="Z2"))
                @test old.params.chi == 32 && old.params.K == 40
                @test length(old.iterations[10].dims) == 26

                # the unreadable file is counted, not fatal
                rm(joinpath(data, "old_format_Z2.jld2"))
                @test add_data!(data, "phi4_real"; db_path=db) == (total=2, inserted=0, skipped=1, failed=1)
            end
        end

        # keywords override the file's values (with a warning when they
        # contradict it); a model function picks the model per file
        mktempdir() do db
            @test_logs (:warn, r"algorithm=\"BTRG\" overrides") (:warn, r"chi=99 overrides") (:warn, r"lambda=0.25 overrides") match_mode=:any add_data!(
                fix("new_format_Trivial.jld2"), fp -> "model_from_function";
                algorithm="BTRG", chi=99, lambda=0.25, db_path=db)
            e = only(query_runs(; db_path=db))
            @test e.params == RunParameters(model="model_from_function", symmetry="Trivial", algorithm="BTRG",
                                            chi=99, K=30, mu0_sq=-0.72128, lambda=0.25)
        end

        # runs from *_PARTIAL files are kept but tagged
        mktempdir() do data
            mktempdir() do db
                cp(fix("new_format_O2.jld2"), joinpath(data, "run_iter60_PARTIAL.jld2"))
                cp(fix("new_format_Trivial.jld2"), joinpath(data, "complete.jld2"))
                add_data!(data, "phi4"; db_path=db)
                part = only(query_runs(; db_path=db, symmetry="O(2)"))
                full = only(query_runs(; db_path=db, symmetry="Trivial"))
                @test is_partial(part) && !is_partial(full)
                @test occursin("partial run", part.iterations[end].notes)
                @test all(isempty(r.notes) for r in part.iterations[1:end-1])
                @test length(part.iterations) == 26                    # data itself unchanged
                @test only(filter(!is_partial, query_runs(; db_path=db))).id == full.id
            end
        end

        # old layout with labelled sectors: symmetry inferred from the labels
        mktempdir() do db
            add_data!(fix("old_format_U1_synthetic.jld2"), "phi4_complex"; algorithm="LoopTNR", db_path=db)
            e = only(query_runs(; db_path=db))
            @test e.params == RunParameters(model="phi4_complex", symmetry="U(1)", algorithm="LoopTNR",
                                            chi=16, K=10, mu0_sq=-0.01, lambda=0.01)
            @test [r.central_charge for r in e.iterations] ≈ [1.02, 1.001]
            @test length(e.iterations[1].sectors) == 3                 # the empty q=1/2 sector is skipped
            @test find_sector(e.iterations[2]; charge=0.5).dims ≈ [0.0625] # half-integer charge (HalfInt `twice`)
            @test find_sector(e.iterations[2]; charge=-1).dims ≈ [0.25, 1.25]
            @test all(r.normalization === missing for r in e.iterations)
        end

        # an HDF5 file that isn't TNRKit output is a failed file, not a crash
        mktempdir() do data
            TACOBELL.h5open(f -> (f["something"] = 1), joinpath(data, "other.jld2"), "w")
            @test_throws ErrorException TACOBELL._jld2_format(joinpath(data, "other.jld2"))
            @test add_data!(data, "m"; db_path=mktempdir()).failed == 1
        end

        @test_throws ArgumentError add_data!(joinpath(FIX, "does-not-exist"), "m"; db_path=mktempdir())

        # symmetry inference for old files, from the charge field names
        sec(; kw...) = ScalingDimSector(charge=Dict(String(k) => Float64(v) for (k, v) in kw), dims=[1.0])
        it(secs...) = [CFTResults(iteration=0, sectors=collect(ScalingDimSector, secs))]
        @test TACOBELL._infer_symmetry(it(sec(charge=0), sec(charge=0.5))) == "U(1)"
        @test TACOBELL._infer_symmetry(it(sec(j=0, s=0), sec(j=1, s=2))) == "O(2)"
        @test TACOBELL._infer_symmetry(it(sec(j=0.5))) == "SU(2)"
        @test TACOBELL._infer_symmetry(it(sec(n=0), sec(n=1))) == "Z2"
        @test TACOBELL._infer_symmetry(it(sec(n=0), sec(n=2))) === nothing    # Z3 or higher: ambiguous
        @test TACOBELL._infer_symmetry(it(ScalingDimSector(dims=[0.0]))) === nothing  # unsectored
        @test TACOBELL._infer_symmetry(it(sec(charge=1), sec(n=1))) === nothing       # inconsistent
    end

    # ── storage format ──────────────────────────────────────────────────────

    # A run with every awkward case the shard format has to survive.
    function tricky_entry(; mu0 = -0.5, seed = 1)
        dims(n, off) = sort([off + 0.123456789 * k + 1e-3 * seed for k in 0:(n - 1)])
        DatabaseEntry(
            params = RunParameters(model="phi4_complex", symmetry="O(2)", algorithm="LoopTNR",
                                   chi=32, K=12, mu0_sq=mu0, lambda=0.5),
            source_file = "run_μ0$(mu0).jld2",
            runtime_s = missing,
            iterations = [
                CFTResults(iteration=0),   # no c, no normalization, no sectors
                CFTResults(iteration=1, normalization=0.25, central_charge=1.0000123456789,
                           notes="a note, with \"quotes\"",
                           sectors=[
                               ScalingDimSector(charge=Dict("j"=>0.5, "s"=>2.0), dims=dims(7, 0.1)),
                               ScalingDimSector(dims=[0.0]),                     # trivial sector
                               ScalingDimSector(charge=Dict("j"=>0.0, "s"=>0.0), dims=Float64[]),
                           ]),
                CFTResults(iteration=2, normalization=-1.5, central_charge=missing,
                           sectors=[ScalingDimSector(charge=Dict("j"=>1.0, "s"=>2.0), dims=dims(3, 5.0))]),
            ],
        )
    end

    function same_entry(a, b; atol)
        a.id == b.id && a.created_at == b.created_at && a.params == b.params &&
        a.source_file == b.source_file && isequal(a.runtime_s, b.runtime_s) &&
        length(a.iterations) == length(b.iterations) &&
        all(zip(a.iterations, b.iterations)) do (x, y)
            x.iteration == y.iteration && isequal(x.normalization, y.normalization) &&
            isequal(x.central_charge, y.central_charge) && x.notes == y.notes &&
            length(x.sectors) == length(y.sectors) &&
            all(zip(x.sectors, y.sectors)) do (s, t)
                s.charge == t.charge && length(s.dims) == length(t.dims) &&
                all(isapprox.(s.dims, t.dims; atol, rtol=0))
            end
        end
    end

    @testset "shard round trip" begin
        mktempdir() do tmp
            e = tricky_entry()
            insert_runs!([e]; db_path=tmp)
            @test length(readdir(joinpath(tmp, "shards"))) == 1
            back = load_entry(e.id; db_path=tmp)
            @test same_entry(e, back; atol=1e-6)            # Float32 dims by default
            @test back.iterations[2].dims[1] == 0.0
            @test find_sector(back.iterations[2]; j=0.5, s=2) !== nothing
        end
        mktempdir() do tmp
            e = tricky_entry()
            old = TACOBELL.DIMS_TYPE[]
            TACOBELL.DIMS_TYPE[] = Float64
            try
                insert_runs!([e]; db_path=tmp)
            finally
                TACOBELL.DIMS_TYPE[] = old
            end
            @test same_entry(e, load_entry(e.id; db_path=tmp); atol=0.0)   # lossless
        end
    end

    @testset "insert_runs!: batches, duplicates, bulk reads, compact!" begin
        mktempdir() do tmp
            batch = [tricky_entry(; mu0=-0.01k, seed=k) for k in 1:40]
            insert_runs!(batch; db_path=tmp)
            @test length(TACOBELL._shard_files(tmp)) == 1
            @test length(query_runs(; db_path=tmp)) == 40

            # many hits from one shard take the read-the-whole-column path
            all_back = query_runs(; db_path=tmp, symmetry="O(2)")
            byid = Dict(e.id => e for e in all_back)
            @test all(same_entry(e, byid[e.id]; atol=1e-6) for e in batch)

            # duplicates: against the database, and within one batch
            @test_throws ErrorException insert_runs!([tricky_entry(; mu0=-0.01)]; db_path=tmp)
            twins = [tricky_entry(; mu0=9.0), tricky_entry(; mu0=9.0)]
            @test_throws ErrorException insert_runs!(twins; db_path=tmp)
            @test length(query_runs(; db_path=tmp)) == 40      # nothing written on error

            # a batch larger than the shard cap is split
            old = TACOBELL.SHARD_MAX_DIMS[]
            TACOBELL.SHARD_MAX_DIMS[] = 25
            try
                insert_runs!([tricky_entry(; mu0=1.0k) for k in 1:4]; db_path=tmp)
            finally
                TACOBELL.SHARD_MAX_DIMS[] = old
            end
            @test length(TACOBELL._shard_files(tmp)) == 3

            # single inserts make small shards; compact! merges them, losing nothing
            for k in 1:3
                insert_run!(tricky_entry(; mu0=10.0 + k).params, tricky_entry().iterations; db_path=tmp)
            end
            ids_before = sort([r["id"] for r in TACOBELL._load_index(tmp)])
            @test compact!(; db_path=tmp) == 6
            @test length(TACOBELL._shard_files(tmp)) == 1
            @test sort([r["id"] for r in TACOBELL._load_index(tmp)]) == ids_before
            @test same_entry(batch[7], load_entry(batch[7].id; db_path=tmp); atol=1e-6)

            @test occursin("47 run(s) in 1 setup(s)", read(generate_catalog(; db_path=tmp), String))
        end
    end

    @testset "import_toml_runs! (legacy format)" begin
        mktempdir() do tmp
            dir = mkpath(joinpath(tmp, "runs"))
            open(joinpath(dir, "11111111-2222-3333-4444-555555555555.toml"), "w") do io
                print(io, """
                created_at = "2026-09-21T11:02:31.803"
                runtime_s = 12.5
                id = "11111111-2222-3333-4444-555555555555"
                source_file = "old.jld2"
                [params]
                model = "phi4_real"
                symmetry = "Z2"
                algorithm = "LoopTNR"
                chi = 16
                K = 10
                mu0_sq = -0.3
                lambda = 0.2
                [[iterations]]
                central_charge = 0.5
                iteration = 0
                notes = ""
                    [[iterations.sectors]]
                    dims = [0.0, 1.0]
                        [iterations.sectors.charge]
                        n = 0.0
                    [[iterations.sectors]]
                    dims = [0.125]
                        [iterations.sectors.charge]
                        n = 1.0
                """)
            end
            db = joinpath(tmp, "db")
            @test import_toml_runs!(dir; db_path=db) == 1
            e = load_entry("11111111-2222-3333-4444-555555555555"; db_path=db)
            @test e.created_at == "2026-09-21T11:02:31.803"
            @test e.runtime_s == 12.5
            @test e.iterations[1].normalization === missing
            @test find_sector(e.iterations[1]; n=1).dims == [0.125]
            @test import_toml_runs!(dir; db_path=db) == 0      # already there: skipped
        end
    end

    @testset "export_web" begin
        # Julia port of decodeRun() in web/index.html, to pin the binary format.
        function decode_run(bytes)
            raw = TACOBELL._zlib_decompress(bytes, 1 << 24)
            @test raw[1:4] == b"TBW1"
            u32(o) = Int(ltoh(reinterpret(UInt32, raw[o+1:o+4])[1]))
            nIter, nSec, nDims, nLab = u32(4), u32(8), u32(12), u32(16)
            o = 20 + nLab
            take(T, n) = (v = ltoh.(reinterpret(T, raw[o+1:o+n*sizeof(T)])); o += n * sizeof(T); collect(v))
            iters = take(Int32, nIter); cc = take(Float64, nIter); spi = take(UInt16, nIter)
            lab = take(UInt16, nSec); nd = take(UInt16, nSec)
            sh = raw[o+1:o+4nDims]
            q = [reinterpret(Int32, UInt8[sh[i], sh[nDims+i], sh[2nDims+i], sh[3nDims+i]])[1] for i in 1:nDims]
            labels = String(raw[21:20+nLab])
            dims = Vector{Vector{Float64}}(); k = 0
            for s in 1:nSec
                acc = 0; v = Float64[]
                for _ in 1:nd[s]; k += 1; acc += q[k]; push!(v, acc / 1e4); end
                push!(dims, v)
            end
            (; iters, cc, spi, lab, dims, labels)
        end

        mktempdir() do tmp
            db = joinpath(tmp, "db"); web = joinpath(tmp, "web")
            e = tricky_entry()
            insert_runs!([e]; db_path=db)
            mkpath(joinpath(web, "runs")); write(joinpath(web, "runs", "stale.json"), "{}")
            export_web(; db_path=db, dir=web)
            @test !isfile(joinpath(web, "runs", "stale.json"))

            idx = read(joinpath(web, "index.json"), String)
            @test count(==('{'), idx) == count(==('}'), idx)
            @test occursin("\"symmetries\":[\"O(2)\"]", idx)
            sid = first(replace(e.id, "-" => ""), 12)
            @test occursin(sid, idx)

            d = decode_run(read(joinpath(web, "runs", sid * ".bin")))
            @test d.iters == [0, 1, 2]
            @test isnan(d.cc[1]) && d.cc[2] == 1.0000123456789 && isnan(d.cc[3])
            @test d.spi == [0, 3, 1]
            @test occursin("\"j\":0.5", d.labels) && occursin("{}", d.labels)
            want = [s.dims for r in e.iterations for s in r.sectors]
            @test length(d.dims) == length(want)
            @test all(all(abs.(a .- b) .<= 0.5e-4 + 1e-9) for (a, b) in zip(d.dims, want))
        end
    end
end

@testset "Owned metadata and integer keys" begin
    m = MolFromSmiles("CO")
    @test user_data_key(m) === UInt(0)
    @test set_user_data_key!(m, typemax(UInt)) === m
    @test user_data_key(m) == typemax(UInt)
    @test set_user_data_key!(AtomView(m, 0), 42) isa AtomView
    @test atom_user_data_key(m, 0) == 42
    @test user_data_key(AtomView(m, 0)) == 42
    for bad in (-1, big(typemax(UInt)) + 1, true)
        @test_throws ArgumentError set_user_data_key!(m, bad)
        @test_throws ArgumentError set_atom_user_data_key!(m, 0, bad)
    end
    @test_throws BoundsError atom_user_data_key(m, 2)
    @test_throws BoundsError set_atom_user_data_key!(m, -1, 1)
    copied = copy(m)
    @test user_data_key(copied) == 0
    @test atom_user_data_key(copied, 0) == 42
    subset = create_subset(m, [0])
    @test user_data_key(subset) == 0
    @test atom_user_data_key(subset, 0) == 42
    added = MolFromSmiles("C")
    add_molecule!(added, m)
    @test atom_user_data_key(added, 1) == 42
    @test user_data_key(added) == 0
    renumber_atoms!(m, [1, 0])
    @test atom_user_data_key(m, 1) == 42
    @test clear_atom_user_data_keys!(m) === m
    @test all(atom_user_data_key(m, i) == 0 for i in 0:1)
    @test user_data_key(m) == typemax(UInt)
    set_user_data_key!(m, 0)
    @test user_data_key(m) == 0
    registry = Dict{UInt,Any}(7 => ["retained by registry"])
    set_user_data_key!(m, 7)
    GC.gc()
    @test registry[user_data_key(m)] == ["retained by registry"]
    @test text_info(m) == String[]
    @test sdf_tags(m) == Pair{String,String}[]
    mktempdir() do directory
        file = joinpath(directory, "tags.sdf")
        MolWriter(file; file_type=:sdf) do writer
            write(writer, MolFromSmiles("CO"))
        end
        data = read(file, String)
        data = replace(data, "\$\$\$\$" => ">  <TAG ONE>\nfirst\nsecond\n\n>  <TAG ONE>\nlast\n\n>  <EMPTY>\n\n\$\$\$\$")
        write(file, data)
        @test isempty(text_info(only(slurp(file))))
        loaded = only(slurp(file; keep_sdf_tags=true))
        @test sdf_tags(loaded) == ["TAG ONE" => "first\nsecond", "TAG ONE" => "last", "EMPTY" => ""]
        @test Dict(sdf_tags(loaded))["TAG ONE"] == "last"
        @test text_info(copy(loaded)) == text_info(loaded)
        records = text_info(loaded)
        @test length(records) == number_records_text_info(loaded)
        records[1] = "changed snapshot"
        @test text_info(loaded)[1] != records[1]
        @test sdf_tags(only(collect(MolReader(file; keep_sdf_tags=true)))) == sdf_tags(loaded)
        loaded = nothing
        GC.gc()
        @test "first" in records
    end
end

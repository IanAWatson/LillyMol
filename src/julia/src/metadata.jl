export user_data_key, set_user_data_key!, atom_user_data_key, set_atom_user_data_key!
export clear_atom_user_data_keys!, number_records_text_info, text_info, sdf_tags

function _metadata_key(value::Integer)
    value isa Bool && throw(ArgumentError("a key must be an unsigned pointer-width integer, not Bool"))
    0 <= value <= typemax(UInt) || throw(ArgumentError("key must fit UInt"))
    return UInt(value)
end

"""
    user_data_key(m::Molecule or AtomView) -> UInt

Return the application-defined integer key.
Zero denotes an empty slot. Keys carry no ownership and are never dereferenced.
A native molecule copy clears its molecule key but copies atom keys. Native
subset construction also copies atom keys. Reordering moves keys with atoms.
An AtomView becomes invalid after structural editing, including reordering.
"""
user_data_key(m::Molecule) = UInt(_user_data_key(m))
user_data_key(a::AtomView) = atom_user_data_key(a.molecule, a.index)

"""
    set_user_data_key!(object::Union{Molecule,AtomView}, key::Integer)

Store an application-defined integer key.
Accept values from zero through `typemax(UInt)`. Zero clears the slot. Return the
object. The integer may represent an ID, flags or an index into a user-owned
registry. Never use this slot for an unrooted Julia object pointer.
"""
set_user_data_key!(m::Molecule, key::Integer) = (_set_user_data_key(m, _metadata_key(key)); m)
set_user_data_key!(a::AtomView, key::Integer) = (set_atom_user_data_key!(a.molecule, a.index, key); a)

"""
    atom_user_data_key(m::Molecule, atom::Integer) -> UInt

Return the application-defined key of a zero-based atom.
The integer is independent of the molecule-level key.
"""
atom_user_data_key(m::Molecule, atom::Integer) = UInt(_atom_user_data_key(m, _atom_index(m, atom)))

"""
    set_atom_user_data_key!(m::Molecule, atom::Integer, key::Integer)

Store the application-defined key of a zero-based atom.
Return the molecule. Keys must fit UInt; zero clears the slot.
"""
function set_atom_user_data_key!(m::Molecule, atom::Integer, key::Integer)
    _set_atom_user_data_key(m, _atom_index(m, atom), _metadata_key(key))
    return m
end

"""
    clear_atom_user_data_keys!(m::Molecule)

Clear all atom keys without changing the molecule key.
Return the molecule. No registry entries are removed automatically.
"""
clear_atom_user_data_keys!(m::Molecule) = (_clear_atom_user_data_keys(m); m)

"""
    number_records_text_info(m::Molecule) -> Integer

Return the number of retained text records.
Read SDF with `keep_sdf_tags=true` to retain its extra text.
"""
number_records_text_info(m::Molecule) = _number_records_text_info(m)

"""
    text_info(m::Molecule) -> Vector{String}

Return independently owned text records in their original order.
The vector preserves duplicate SDF headers, blank lines and multiline values.
It is a snapshot; changing it does not modify the molecule.
"""
text_info(m::Molecule) = _text_info(m)

"""
    sdf_tags(m::Molecule) -> Vector{Pair{String,String}}

Return ordered SDF tag pairs, preserving duplicate tags.
Multiline values are joined with newlines; blank records terminate values.
Text outside tag records is ignored. Tag names retain spaces. Use `Dict(sdf_tags(m))`
only when losing duplicates and order is acceptable (the last value wins, as in
Python's dictionary API). Input must have been read with `keep_sdf_tags=true`.
"""
function sdf_tags(m::Molecule)
    result = Pair{String,String}[]
    tag = nothing
    lines = String[]
    function finish!()
        isnothing(tag) || push!(result, tag => join(lines, '\n'))
        empty!(lines)
    end
    for line in text_info(m)
        header = match(r"^>[^<]*<([^>]+)>", line)
        if !isnothing(header)
            finish!()
            tag = String(header.captures[1])
        elseif isempty(line)
            finish!()
            tag = nothing
        elseif !isnothing(tag)
            push!(lines, line)
        end
    end
    finish!()
    return result
end

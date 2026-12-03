module SAIGACartesianMPI

using MPI

export PeriodicHalo1DPlan,
       forward_halo!,
       reverse_halo!

"""
Communication plan for a one-dimensional periodic Cartesian decomposition.

The field layout is `[left ghost, owned..., right ghost]`. This legacy profile
is retained for the explicit Region Program comparison examples. The public
direct-Enzyme path uses the adapter contract exported by the SAIGA package.
"""
struct PeriodicHalo1DPlan{C}
    comm::C
    left_rank::Int
    right_rank::Int
    tag_base::Int
end

function PeriodicHalo1DPlan(comm; tag_base::Int=2300)
    rank = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)
    nranks > 0 || throw(ArgumentError("communicator must contain a rank"))
    return PeriodicHalo1DPlan(
        comm,
        mod(rank - 1, nranks),
        mod(rank + 1, nranks),
        tag_base,
    )
end

function epoch_tags(plan::PeriodicHalo1DPlan, reverse::Bool)
    offset = reverse ? 100 : 0
    return plan.tag_base + offset + 1, plan.tag_base + offset + 2
end

"""Copy boundary-owned primal values into the two ghost slots."""
function forward_halo!(plan::PeriodicHalo1DPlan, field)
    length(field) >= 3 || throw(DimensionMismatch(
        "a halo field needs two ghosts and an owned value",
    ))
    send_left = [field[2]]
    send_right = [field[end - 1]]
    recv_left = similar(send_left)
    recv_right = similar(send_left)
    tag_to_left, tag_to_right = epoch_tags(plan, false)
    requests = MPI.Request[
        MPI.Irecv!(recv_left, plan.left_rank, tag_to_right, plan.comm),
        MPI.Irecv!(recv_right, plan.right_rank, tag_to_left, plan.comm),
        MPI.Isend(send_left, plan.left_rank, tag_to_left, plan.comm),
        MPI.Isend(send_right, plan.right_rank, tag_to_right, plan.comm),
    ]
    MPI.Waitall!(requests)
    field[1] = recv_left[1]
    field[end] = recv_right[1]
    return field
end

"""
Apply the transpose of `forward_halo!` to a cotangent field.

Ghost cotangents are sent back and accumulated into the owning boundary
entries. The consumed ghost slots are cleared to expose double-counting bugs.
"""
function reverse_halo!(plan::PeriodicHalo1DPlan, dfield)
    length(dfield) >= 3 || throw(DimensionMismatch(
        "a halo field needs two ghosts and an owned value",
    ))
    send_left = [dfield[1]]
    send_right = [dfield[end]]
    recv_first = similar(send_left)
    recv_last = similar(send_left)
    tag_to_left, tag_to_right = epoch_tags(plan, true)
    requests = MPI.Request[
        MPI.Irecv!(recv_first, plan.left_rank, tag_to_right, plan.comm),
        MPI.Irecv!(recv_last, plan.right_rank, tag_to_left, plan.comm),
        MPI.Isend(send_left, plan.left_rank, tag_to_left, plan.comm),
        MPI.Isend(send_right, plan.right_rank, tag_to_right, plan.comm),
    ]
    MPI.Waitall!(requests)
    dfield[2] += recv_first[1]
    dfield[end - 1] += recv_last[1]
    dfield[1] = zero(eltype(dfield))
    dfield[end] = zero(eltype(dfield))
    return dfield
end

end # module

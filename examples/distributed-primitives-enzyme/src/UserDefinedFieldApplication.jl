module UserDefinedFieldApplication

using ..UserDefinedField: MiniField, make_work!, local_objective

export objective!

"""
The application owns its workflow and receives exchange/reduce capabilities
from its caller. It has no dependency on a communication or AD implementation.
"""
function objective!(operations, work::MiniField, input::MiniField, alpha)
    make_work!(work, input, alpha)
    operations.exchange(work)
    return operations.reduce(local_objective(work))
end

end # module

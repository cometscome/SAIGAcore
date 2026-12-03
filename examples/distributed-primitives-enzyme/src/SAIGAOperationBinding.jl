module SAIGAOperationBinding

using SAIGA

export bind_operations

"""
Bind application capability names to borrowed SAIGA plans.
The caller retains ownership of the plans and closes them after all AD calls.
"""
bind_operations(halo, reduction) = (
    exchange=SAIGA.ExchangeOperation(halo),
    reduce=SAIGA.AllreduceSumOperation(reduction),
)

end # module

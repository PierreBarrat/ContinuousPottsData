"""
    load_model(;
        model=nothing,
        model_file=nothing,
        family=nothing,
    )

Load model by order of arguments:
- if `model` is provided, return it
- else if `model_file`, run `read_graph` and return
- else load using the `families` dict, from key `family`

*Note*: `family` should be of size two, like ("PF00014", "potts") or ("PF00072", "profile").
"""
function load_model(;
    model=nothing,
    model_file=nothing,
    family=nothing,
)
    if count(isnothing, (model, model_file, family)) < 2
        @warn """Expected two keyword arguments to be nothing and the third one provided
        Got `($model, $model_file, $family)`.
        Using the first non `nothing` argument.
        """
    end

    return if !isnothing(model)
        model
    elseif !isnothing(model_file)
        @info "Reading dca graph from $model_file"
        read_graph(model_file)
    elseif !isnothing(family)
        modtype = string(family[2])
        fam = string(family[1])
        model_file = CP.ref_families[fam][modtype]["file"] |> projectdir
        @info "Reading dca graph from $model_file"
        read_graph(model_file)
    else
        throw(ArgumentError(
            "At least one of the keyword arguments needs to be provided."
        ))
    end
end

"""
    unscaled_total_substitution_rate(sequence, potts, step_type)

Return the total substitution rate of the sequence *unscaled*.
"""
function unscaled_total_substitution_rate(sequence, potts, step_type)
    return sum(PottsEvolver.transition_rates(sequence, potts, step_type))
end

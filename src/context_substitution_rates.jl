
###################### Utils to compute Ri ######################
#===============================================================##===============================================================#



###################### Utils to compute Ri ######################


function context_dependent_probability(sequence, potts; local_field=similar(potts.h))
    (; L, q) = size(potts)
    local_field .= potts.h
    for i in 1:L, a in 1:q
        local_field[a, i] += sum(1:L) do j
            b = sequence[j]
            potts.J[a, b, i, j]
        end
    end
    return softmax_mat!(local_field)
end

function Ri_context(sequence, potts, step_type)
    # Return UNNORMALIZED rates
    (; L) = size(potts)
    p = context_dependent_probability(sequence, potts)
    site_rates = if step_type == :gibbs
        map(i -> compute_Ri_gibbs(p[:, i]), 1:L)
    elseif step_type == :glauber
        map(i -> compute_Ri_glauber(p[:, i]), 1:L)
    elseif step_type in (:metropolis, :metro)
        map(i -> compute_Ri_metropolis(p[:, i]), 1:L)
    elseif step_type == :sqrt
        map(i -> compute_Ri_sqrt(p[:, i]), 1:L)
    elseif step_type == :mutsel
        map(i -> compute_Ri_mutsel(p[:, i]), 1:L)
    else
        error("Unknown step type $step_type")
    end
    return site_rates
end

compute_Ri_gibbs(π_cond) = 1 - sum(x -> x^2, π_cond)
function compute_Ri_glauber(π_cond)
    R = 0
    q = length(π_cond)
    for a in 1:q, b in Iterators.filter(!=(a), 1:q)
        R += π_cond[b]*π_cond[a]/(π_cond[a]+π_cond[b])
    end
    return R
end
function compute_Ri_metropolis(π_cond)
    R = 0
    q = length(π_cond)
    for a in 1:q, b in Iterators.filter(!=(a), 1:q)
        R += π_cond[a] * min(1, π_cond[b]/π_cond[a])
    end
    return R
end
function compute_Ri_sqrt(π_cond)
    R = 0
    q = length(π_cond)
    for a in 1:q, b in Iterators.filter(!=(a), 1:q)
        R += sqrt(π_cond[a] * π_cond[b])
    end
    return R
end
function compute_Ri_mutsel(π_cond)
    R = 0
    q = length(π_cond)
    for a in 1:q, b in Iterators.filter(!=(a), 1:q)
        dR = if abs(π_cond[a] - π_cond[b]) < 1e-8
            1.0
        else
            (π_cond[a]*π_cond[b])/(π_cond[a] - π_cond[b]) * log(π_cond[a]/π_cond[b])
        end
        R += dR
    end
    return R
end

function softmax_mat!(H)
    q, L = size(H)
    for i in 1:L

        max_val = -Inf
        for a in 1:q
            if H[a, i] > max_val
                max_val = H[a, i]
            end
        end
        # exponentiate col

        for a in 1:q
            H[a, i] = exp(H[a, i] - max_val)
        end
        # foreach(a -> H[a, i] = exp(H[a, i] - max_val), 1:q)
        # normalize col

        Z = sum(a -> H[a, i], 1:q)
        for a in 1:q
            H[a, i] = H[a, i]/Z
        end
    end
    return H
end

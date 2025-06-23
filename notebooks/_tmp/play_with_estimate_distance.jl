### A Pluto.jl notebook ###
# v0.20.9

using Markdown
using InteractiveUtils

# ╔═╡ e4d07459-0c87-4b00-88b7-abfddb88d8ca
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 4ca06357-e8b6-4924-816c-f4ab5d8c635c
begin
	using BenchmarkTools
	using BioSequenceMappings
	using ContinuousPotts
	using DelimitedFiles
	using Distributions
	using LinearAlgebra
	using Logging, LoggingExtras
	using MultivariateStats
	using PottsEvolver
	using PlutoUI
	using Optimization
	using OptimizationOptimJL
	using Random
	using Profile, ProfileView
	using StatsBase
	using StatsPlots
end

# ╔═╡ f8cf4405-b7ec-47e4-8ebd-c409ddcfd551
fam = "PF00014"

# ╔═╡ 5c3325ac-6178-47c9-9603-5fff0ed14dfa
step_type = :glauber

# ╔═╡ cbb015c1-3c32-4372-a357-c6a06405f1b6
profile = let
	profile = CP.load_model(; family=(fam, "profile"))
	PottsEvolver.set_gauge!(profile)
end

# ╔═╡ 5e879343-6cae-41da-b02e-5d88804d1d71
(; L, q) = size(profile)

# ╔═╡ 16a5c38b-7216-40f8-9d43-6326e135ab56
M = 1000 # number of pairs of root/leaf

# ╔═╡ 304453a3-c0be-4b13-b35a-ea2a00d2642f
time_vals = range(.1, 3, length=M) # branch length for each pair

# ╔═╡ 72a9456c-3e87-42aa-9efd-660579940d28
function generate_sequence_pairs(
	M, time_vals, model, step_type; burnin=4
)
	burnin = 3 # should be enough to decorrelate if profile. Not if Potts
	p = SamplingParameters(;
		sampling_type=:continuous,
		burnin, 
		step_type,
	)

	# idea: I want pairs of sequences separated by times t1, t2, t3 ... 
	# use mcmc_sample with time values cumsum(T0, t1, T0, t2, ...)
	# where T0 is the burnin
	interval_times = Float64[]
	for Δt in time_vals
		push!(interval_times, burnin)
		push!(interval_times, Δt)
	end
	time_vals_sampling = cumsum(interval_times)

	# sample
	sequences = mcmc_sample(
		model, time_vals_sampling, p; 
		init=:random_aa, alignment_output=false, verbose=1, 
	)[1]
	roots = sequences[1:2:end]
	leaves = sequences[2:2:end]
	return roots, leaves
end

# ╔═╡ b9c5a2d1-be27-49cc-a0c8-8fdd0b8fb10e
CP.ref_families[fam]["profile"]["av_sub_rate_model"]

# ╔═╡ 4159931d-e891-4a3a-b143-b6c6dcc0a79e
roots, leaves = generate_sequence_pairs(M, time_vals, profile, step_type)

# ╔═╡ 10cfd5e5-5111-42f6-8541-39f4bc6e7850
Qs = CP.transition_rates(profile, step_type)

# ╔═╡ 8f67a03f-7c4f-4dab-9b62-5349b51099a7
diag(Qs[1])

# ╔═╡ c679de2c-d755-45c5-ab94-2853faaf4251
π = mapreduce(hcat, eachcol(profile.h)) do h
	exp.(h) / sum(exp.(h))
end;

# ╔═╡ 5ef1b030-14b7-4314-90e8-22d1aa624043
Ri = map(1:L) do i
	Q = Qs[i]
	p = π[:, i]
	dot(diag(Q), p)
end

# ╔═╡ a15aa28d-aae5-4b7f-9d57-80ca47c668a4
mean(Ri)

# ╔═╡ c21f60dd-e813-4053-aec7-9d0a8b272fe2
diagonalized_Qs = map(Qs) do Q
	λ, P = eigen(Q)
	P, λ, inv(P)
end;

# ╔═╡ d355c215-626d-4762-8b8e-1b10a984c491
profile.h[:, 1]

# ╔═╡ eb79e542-3720-41a1-bd16-d53959e8b54e
let
	i = 5
	s1 = roots[i]
	s2 = leaves[i]
	@info "t=$(time_vals[i])"
	@time CP._maximum_likelihood_distance(s1, s2, diagonalized_Qs)
end

# ╔═╡ 4ea05855-c240-448f-bda3-df6331efca3c
inferred_distances, _ = CP.maximum_likelihood_distance(
	roots, leaves, profile, step_type
)

# ╔═╡ 8285541c-2065-4e20-a40a-22ffd70acd36
let
	scatter(time_vals, inferred_distances)
	plot!(
		[0, maximum(time_vals)], [0, maximum(time_vals)];
		label="", line=(:black, :dash)
	)
end

# ╔═╡ Cell order:
# ╠═e4d07459-0c87-4b00-88b7-abfddb88d8ca
# ╠═4ca06357-e8b6-4924-816c-f4ab5d8c635c
# ╠═f8cf4405-b7ec-47e4-8ebd-c409ddcfd551
# ╠═5c3325ac-6178-47c9-9603-5fff0ed14dfa
# ╠═cbb015c1-3c32-4372-a357-c6a06405f1b6
# ╠═5e879343-6cae-41da-b02e-5d88804d1d71
# ╠═16a5c38b-7216-40f8-9d43-6326e135ab56
# ╠═304453a3-c0be-4b13-b35a-ea2a00d2642f
# ╠═72a9456c-3e87-42aa-9efd-660579940d28
# ╠═b9c5a2d1-be27-49cc-a0c8-8fdd0b8fb10e
# ╠═4159931d-e891-4a3a-b143-b6c6dcc0a79e
# ╠═10cfd5e5-5111-42f6-8541-39f4bc6e7850
# ╠═8f67a03f-7c4f-4dab-9b62-5349b51099a7
# ╠═c679de2c-d755-45c5-ab94-2853faaf4251
# ╠═5ef1b030-14b7-4314-90e8-22d1aa624043
# ╠═a15aa28d-aae5-4b7f-9d57-80ca47c668a4
# ╠═c21f60dd-e813-4053-aec7-9d0a8b272fe2
# ╠═d355c215-626d-4762-8b8e-1b10a984c491
# ╠═eb79e542-3720-41a1-bd16-d53959e8b54e
# ╠═4ea05855-c240-448f-bda3-df6331efca3c
# ╠═8285541c-2065-4e20-a40a-22ffd70acd36

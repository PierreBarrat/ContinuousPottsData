### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ 3576be72-e5a0-4dc7-96fa-3a16f488f4bc
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 58b3db1b-b145-407f-af90-a8ef0fb9336d
begin
	using BioSequenceMappings
	using DataFrames
	using DataFramesMeta
	using Distributions
	using Logging, LoggingExtras
	using PottsEvolver
	using ContinuousPotts
	using PlutoUI
	using StatsBase
	using StatsPlots
end

# ╔═╡ a65db4b1-e8c6-4bdf-a953-7a064cdc6365
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 32187539-45d2-4690-8eb1-bb78010c444f
PlutoUI.TableOfContents()

# ╔═╡ dcd29823-b6d9-4faa-ae71-51d3cd5da8a1
md"# Setup"

# ╔═╡ 70005fee-03d3-4471-8677-3eab9f1825f9
Plots.default(; pubfig(18)...)

# ╔═╡ caa478fd-1ce7-4a25-9b1f-fa69e7dd160a
ref_families = CP.ref_families;

# ╔═╡ 9ca7c650-880e-4683-8b4f-6696125a8c2e
begin
	family = "PF00072"
	step_type = :glauber
end

# ╔═╡ ed79dfaa-80a4-45fe-b365-f49b115c04ca
profile = CP.load_model(family=(family, "profile"))

# ╔═╡ d84f6dcd-c247-40b3-b962-81a8c09b187c
(;L, q) = size(profile)

# ╔═╡ 361d2181-d729-49fb-aca0-3caaec26f84e
Rmodel = ref_families[family]["profile"]["av_sub_rate_model"]["aa"][string(step_type)]

# ╔═╡ bec06dad-7136-40b3-8d05-96cb4813633b
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:discrete,
		step_type=:gibbs,
		Teq=2*L,
		burnin=5*L,
	)
	mcmc_sample(
		profile, 1000, params; 
		init=:random_aa, progress_meter=false, alignment_output=false
	)
end

# ╔═╡ c8afd6ca-2cd4-46ff-b80b-01781c711629
energies_eq = map(s -> energy(s, profile), eq_sample.sequences)

# ╔═╡ 8aec6245-85db-43bd-bbc4-408d704a2f94
md"""
# Results
"""

# ╔═╡ 58575ac8-0b4a-408b-bc25-6710184d5d1c
md"""
## Theory

For glauber we have for $a\neq b$

$$\begin{align}
Q^i_{ab} &= \frac{1}{1+e^{h_i(a)-h_i(b)}}\\
&= \frac{\pi_i(b)}{\pi_i(a) + \pi_i(b)}.
\end{align}$$

The average site-specific rate is thus 

$$\begin{align}
R_i &= \sum_{a=1}^q \pi_i(a) \sum_{b \neq a}Q^i_{ab}\\
&= \sum_{a \neq b} \frac{\pi_i(a)\pi_i(b)}{\pi_i(a) + \pi_i(b)},
\end{align}$$
where the last sum goes over pairs $(a,b)$ such that $a\neq b$. 
"""

# ╔═╡ a5677bf1-94b1-422d-9352-5da2f60e2591
md"""
## Site-specific rates
"""

# ╔═╡ 9e1b9895-b761-4d32-9d50-e07639ea8ea2
Ri_observed = mean(eq_sample.sequences) do s
	Q = PottsEvolver.transition_rates(s, profile, step_type)
	vec(sum(Q, dims=1))
end/Rmodel*L

# ╔═╡ 4dfb9163-637a-4389-9b4c-c35e84f5e0cc
md"""
## Link with conservation
"""

# ╔═╡ 9c6f158b-f605-4552-866a-5cdbd9ab300c
md"""
In gibbs, we have 

$$R_i = 1 - \sum_a \pi_i(a)^2,$$

which is decreasing with increasing conservation as measured by $\sum_a \pi_i(a)^2$.
With glauber, the expression is 

$$R_i = \sum_{a \neq b} \frac{\pi_i(a)\pi_i(b)}{\pi_i(a) + \pi_i(b)}.$$
Is this also linked with conservation? It's a bit less clear to me. 
"""

# ╔═╡ 702173f8-b065-4f7d-b200-2df056e1a6f7
let
	R = 0
	p = ones(Float64, q) / q
	for a in 1:q, b in Iterators.filter(!=(a), 1:q)
		R += p[b]*p[a]/(p[a]+p[b])
	end
	R
end

# ╔═╡ a3ab65b6-558c-45fc-a086-280ce48c63cf
q*(q)

# ╔═╡ ebd19797-9e8d-4bde-bde7-5b078d9fe745
md"""
# Utils
"""

# ╔═╡ 4b03dee6-bf1b-47d6-88b8-2fb19e79b9eb
function normalize!(x)
	Z = sum(x)
	x .= x/Z
	return x
end

# ╔═╡ a0dae64b-341c-4e40-b207-75a2426d3b7c
π = let
	π = zeros(Float64, q, L)
	for i in 1:L
		π[:, i] .= normalize!(exp.(profile.h[:, i]))
	end
	π
end;

# ╔═╡ db6c5aa9-730b-4955-abbd-5fe6f52bf4e2
Si = [entropy(π[:,i]) for i in 1:L] # site entropy

# ╔═╡ 4c69c020-3827-4fec-a8c8-3b18b193cac4
Gi = [sum(π[:,i].^2) for i in 1:L] # Gibbs-like conservation

# ╔═╡ 0782d840-4021-4c9f-90ef-9e9de19ac15f
function compute_Ri_theory(i)
	R = 0
	for a in 1:q, b in Iterators.filter(!=(a), 1:q)
		R += π[b,i]*π[a,i]/(π[a,i]+π[b,i])
	end
	return R
end

# ╔═╡ 6e3bc5f4-ff40-4ded-9714-a9d4b9805eb6
Ri_theory = [compute_Ri_theory(i) for i in 1:L]/Rmodel*L

# ╔═╡ 29120952-0ac6-42db-a100-dca16405b8fc
let p = plot()
	scatter!(Ri_theory, Ri_observed, label="")
	plot!([0,2], [0,2], line=(:black, :dash), label="")
	plot!(
		xlabel="Ri - theory",
		ylabel="Ri - empirical",
		title="profile - $step_type"
	)
end

# ╔═╡ bcc76759-473a-474c-ae42-c4d21d9b5ec7
Ri_glauber = [compute_Ri_theory(i) for i in 1:L]/Rmodel*L

# ╔═╡ b130343e-471b-435f-a958-982a55ed7bb2
let p = plot()
	scatter!(Si, log.(1 .- Gi), label="Ri - Gibbs")
	scatter!(Si, log.(Ri_glauber), label="Ri - Glauber")
	plot!(
		xlabel="site-specific entropy",
		ylabel="log(Ri)",
	)
end

# ╔═╡ Cell order:
# ╠═3576be72-e5a0-4dc7-96fa-3a16f488f4bc
# ╠═58b3db1b-b145-407f-af90-a8ef0fb9336d
# ╠═32187539-45d2-4690-8eb1-bb78010c444f
# ╠═dcd29823-b6d9-4faa-ae71-51d3cd5da8a1
# ╠═a65db4b1-e8c6-4bdf-a953-7a064cdc6365
# ╠═70005fee-03d3-4471-8677-3eab9f1825f9
# ╠═caa478fd-1ce7-4a25-9b1f-fa69e7dd160a
# ╠═9ca7c650-880e-4683-8b4f-6696125a8c2e
# ╠═ed79dfaa-80a4-45fe-b365-f49b115c04ca
# ╠═d84f6dcd-c247-40b3-b962-81a8c09b187c
# ╠═361d2181-d729-49fb-aca0-3caaec26f84e
# ╠═a0dae64b-341c-4e40-b207-75a2426d3b7c
# ╠═bec06dad-7136-40b3-8d05-96cb4813633b
# ╠═c8afd6ca-2cd4-46ff-b80b-01781c711629
# ╟─8aec6245-85db-43bd-bbc4-408d704a2f94
# ╟─58575ac8-0b4a-408b-bc25-6710184d5d1c
# ╟─a5677bf1-94b1-422d-9352-5da2f60e2591
# ╠═9e1b9895-b761-4d32-9d50-e07639ea8ea2
# ╠═6e3bc5f4-ff40-4ded-9714-a9d4b9805eb6
# ╟─29120952-0ac6-42db-a100-dca16405b8fc
# ╟─4dfb9163-637a-4389-9b4c-c35e84f5e0cc
# ╟─9c6f158b-f605-4552-866a-5cdbd9ab300c
# ╠═db6c5aa9-730b-4955-abbd-5fe6f52bf4e2
# ╠═4c69c020-3827-4fec-a8c8-3b18b193cac4
# ╠═bcc76759-473a-474c-ae42-c4d21d9b5ec7
# ╟─b130343e-471b-435f-a958-982a55ed7bb2
# ╠═702173f8-b065-4f7d-b200-2df056e1a6f7
# ╠═a3ab65b6-558c-45fc-a086-280ce48c63cf
# ╟─ebd19797-9e8d-4bde-bde7-5b078d9fe745
# ╠═0782d840-4021-4c9f-90ef-9e9de19ac15f
# ╠═4b03dee6-bf1b-47d6-88b8-2fb19e79b9eb

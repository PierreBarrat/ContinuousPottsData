### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ ebed16c6-beea-409e-8067-ed67305975e7
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ a1b290a9-a952-4acf-956a-2241e9730400
begin
	using BioSequenceMappings
	using DataFrames
	using DataFramesMeta
	using Distributions
	using Logging, LoggingExtras
	using MultivariateStats
	using PottsEvolver
	using ContinuousPotts
	using PlutoUI
	using StatsBase
	using StatsPlots
end

# ╔═╡ b9af6085-cdb1-46c3-9d42-63c71bbaa877
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ d8a1ec10-685d-4c86-bcd5-6a977aac241b
Plots.default(; pubfig(18)...)

# ╔═╡ b0e0847d-024a-47ef-aa20-a7edc7b4cb47
PlutoUI.TableOfContents()

# ╔═╡ 3a7bc981-0efc-46c6-93be-5021ad9ef69d
mm = Plots.PlotMeasures.mm

# ╔═╡ 9d25d84a-c2cd-465c-80e3-5463508c8326
md"# Setup"

# ╔═╡ 1bd2d553-e64b-4c1a-a505-d581be31060e
ref_families = CP.ref_families;

# ╔═╡ 56a9594f-972a-4d58-9d03-95a99d222b06
family = "PF00072"

# ╔═╡ 402ffe96-835a-4763-98fd-22eff1077d35
profile = CP.load_model(family=(family, "profile"))

# ╔═╡ 2549d0bf-4384-4aa0-acf4-90dae73f910d
potts = let
	potts = CP.load_model(family=(family, "potts"))
	PottsEvolver.set_gauge!(potts)
	# potts.J[:, :, 1, :] .= 0. # for testing
	potts
end

# ╔═╡ 567ff032-9487-4621-a1d9-e36d01a13fd8
(;L, q) = size(potts)

# ╔═╡ f9c7e205-13b3-4a77-90c2-f647f128f69e
step_type_list = [:gibbs, :glauber, :metropolis, :sqrt]

# ╔═╡ dcddffad-a998-4b39-9441-42381d48bccf
ref_step_type = :glauber

# ╔═╡ 27d961a0-cb0d-4d84-9fda-9d66b689e541
π_profile = CP.softmax_mat!(copy(profile.h));

# ╔═╡ 031d6bd3-209c-4eb3-a288-6fac831785d9
M = 1_000 # number of natural sequences to use

# ╔═╡ c69bfeb0-67ae-484d-b105-07ed9aa7a06a
natural = let
	fastafile = projectdir(CP.ref_families[family]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	if size(aln, 2) > M 
		aln = BioSequenceMappings.subsample_random(aln, M)
	end
	# natural as vector of AASequence
	map(AASequence, aln)
end

# ╔═╡ e8b70a0b-5bce-41cf-abea-905b8b624be0
md"""
## Definition: site-specific substitution rates
"""

# ╔═╡ b65bff6e-965f-4086-b745-c5409e47f72c
md"""
The dynamics of the Potts model is defined by the set of matrices $\tilde{Q}(\mathbf{a})_{ib}$ that quantify the (unnormalized) rate of occurence of substitutions at position $i$ to amino acid $b$ in sequence $\mathbf{a}$. For example, in the Glauber dynamics we have 

$$\tilde{Q}(\mathbf{a})_{ib} = \frac{1}{1+e^{\Delta H}}$$
where $\Delta H$ is the change in energy from sequence $\mathbf{a}$ to the mutated sequence. 
Note that the *total* substitution rate of sequence $\mathbf{a}$ at position $i$ can be defined as 

$$\tilde{Q}(\mathbf{a})_i = \sum_{b\neq a_i} \tilde{Q}(\mathbf{a})_{ib}.$$

We want these dynamics to be normalized so that the average total substitution rate over sequences is one. To achieve this, we define the normalization constant $\Omega^{potts}$: 

$$\begin{align}
\Omega^{potts} &= \frac{1}{L} \sum_i \left\langle \sum_{b\neq a_i}\tilde{Q}(\mathbf{a})_{ib} \right\rangle_P\\
&= \left\langle \sum_{b\neq a_i}\tilde{Q}(\mathbf{a})_{ib} \right\rangle_{i, P}
\end{align}$$
where the averages over sequences and positions can be performed in any order.
We then simply define 

$$Q = \frac{\tilde{Q}}{\Omega^{potts}}$$
to obtain a normalized dynamic. 
"""

# ╔═╡ 0e73d18c-e5c1-4ebe-babd-f9f19ed72ff3
md"""
### Average site rate

We define the average rate at site $i$ as follows: 

$$R_i = \left\langle \sum_{b\neq a_i} Q(\mathbf{a})_{ib} \right\rangle_P .$$
This is the inverse of the average waiting time to the next substitution at site $i$ if the specific sequence $\mathbf{a}$ is unknown. 

For a profile model, this simplifies as $Q(\mathbf{a})_{ib}$ depends only on $a_i$ and not on the context: 

$$R_i^{profile} = \sum_a \pi_i (a) \sum_{b\neq a} Q^i_{ab}.$$
"""

# ╔═╡ bf98a795-b4b8-47e0-ac8f-cf6f54283921
md"""
### Context-dependent rates

We define the context-dependent average rate at site $i$ as follows: 

$$R_i(\mathbf{a}_{\backslash i}) = \sum_{c=1}^q P_i(c\vert \mathbf{a}_{\backslash i})\sum_{b \neq c} Q(\sigma(\mathbf{a}_{\backslash i}, i, c)_{ib}$$
where $\sigma(\mathbf{a}_{\backslash i}, i, c)$ is the sequence that has context $\mathbf{a}_{\backslash i}$ at positions $j \neq i$ and state $c$ at position $i$. 
$P_i(\cdot \vert \mathbf{a}_{\backslash i})$ is the conditional distribution at position $i$ given a context: 

$$P_i(c \vert \mathbf{a}_{\backslash i}) = \frac{P(\sigma(\mathbf{a}_{\backslash i}, i, c))}{P(\mathbf{a}_{\backslash i})}.$$
$R_i(\mathbf{a}_{\backslash i})$ is interpreted as the inverse waiting time to the next substitution at position $i$ given the context $\mathbf{a}_{\backslash i}$ but with an unspecified starting state $a_i$. 

**Notes**: 
- it can be shown that if $Q$ is normalized, so are the context dependent rates, that is 

$$\left\langle R_i(\mathbf{a}_{\backslash i}) \right\rangle_{i,P} = 1.$$
- the sequence total substitution rate $\sum_{i,b} Q(\mathbf{a})_{ib}$ is different from the sum of context-dependent substitution rates $\sum_i R_i(\mathbf{a})$.  
- In the case of the profile model, the context does not matter and the context-dependent rate is equal to the average rate at site $i$: 

$$R_i^{profile}(\mathbf{a}_{\backslash i}) = R_i^{profile}.$$
"""

# ╔═╡ 196199ac-d6e7-4dd0-a4e0-74e9bd8a3792
function compute_Ri(sequences, model, step_type)
	R_context = mapreduce(hcat, sequences) do sequence
		CP.Ri_context(sequence, model, step_type)
	end
	# Each col of R_context is a vector of length L, corresponding to one sequence
	# the average of the sum of those columns should be L
	# since the average rate of evolution accross natural sequences should be L 
	R_av = mean(R_context, dims=2) |> vec 

	# normalizing over sequences & positions 
	Ω = mean(R_av)
	R_context ./= Ω
	R_av ./= Ω
	
	return R_av, R_context, Ω
end

# ╔═╡ af7ab796-6555-4abc-9d16-d296cb9545f3
Ri_av_potts, Ri_context, Ω_potts = let
	Rav = Dict()
	Rcon = Dict()
	Ω = Dict()
	for s in step_type_list
		Rav[s], Rcon[s], Ω[s] = compute_Ri(natural, potts, s)
	end
	Rav, Rcon, Ω
end

# ╔═╡ 7ef084c9-909f-4d94-844e-8e692e25182e
Ri_av_profile, Ω_profile = let
	Rav = Dict()
	Ω = Dict()
	for s in step_type_list
		Rav[s], _, Ω[s] = compute_Ri(natural[1:1], profile, s)
	end
	Rav, Ω
end

# ╔═╡ 02ca3e84-6f8e-4df9-9347-f77c6e956200
Ri_av_profile

# ╔═╡ f4884a56-73e6-4c22-88d5-0501a3a9b4e5
md"""
# Results
"""

# ╔═╡ e1c17cdc-7f97-4982-83e1-8b476ae7b76d
md"""
## Normalization constants $\Omega$ 
"""

# ╔═╡ e54af0b4-608a-4f83-a66d-4b8397ab7ace
md"""
The normalization constant $\Omega$ transforms "real" time used in the Gillespie dynamics into an evolutionary distance based on substitution rate. 
The results below show that 

$$\Omega^{profile} > \Omega^{potts},$$ 
showing that the profile model evolves quicker than the Potts if real time is considered. In other words, for un-normalized matrices and a simulation of fixed duration $\Delta t$, the profile model will accumulate more substitutions than the Potts.
"""

# ╔═╡ cedc6f57-b036-4f61-9bda-588122617c65
function Omega(sequences, model, step_type)
	return if sum(model.J) ≈ 0. # profile: use just one sequence
		mean(CP.Ri_context(sequences[1], model, step_type))
	else # potts: need to average over sequences
		mean(sequences) do sequence
			mean(CP.Ri_context(sequence, model, step_type))
		end
	end
end

# ╔═╡ 7a8d060a-8d1f-460f-bf4a-ba2a93c7d669
let p = plot()
	Ω_potts = map(s -> Ω_potts[s], step_type_list)
	Ω_profile = map(s -> Ω_profile[s], step_type_list)
	groupedbar!(
		string.(step_type_list), hcat(Ω_potts, Ω_profile);
		label=["Potts" "Profile"], lw=2, 
	)
	plot!(
		ylabel="Ω", 
	)
end

# ╔═╡ b8d64acb-4f55-42df-bfbe-2494e93ee243
let
	Ω_potts = map(s -> Ω_potts[s], step_type_list)
	Ω_profile = map(s -> Ω_profile[s], step_type_list)
	Ω_profile ./ Ω_potts 
end

# ╔═╡ f9395df2-aa06-4280-aaa9-1e2d00e187f2
md"""
## Average rates: profile vs. Potts
"""

# ╔═╡ 37cb78d1-22a7-4f2e-a4f0-899d1de5ac82
md"""
It turns out that 

$$R_i^{potts} \simeq R_i^{profile}.$$
In other words, averaged over all contexts, the evolutinary rates of a Potts and a profile model are the same! 

*Note*: for Gibbs, there are some significant differences between Potts and profile. I don't know why.
"""

# ╔═╡ c329814c-4f75-476c-b7d3-2221811d4040
let 
	plts = map(step_type_list) do step_type
		p = scatter(Ri_av_profile[step_type], Ri_av_potts[step_type], label="")
		xlim, ylim = xlims(p), ylims(p)
		plot!(collect(ylim), collect(ylim), line=(:black, :dash), label="")
		plot!(
			xlabel="<Ri> - profile",
			ylabel="<Ri> - potts",
			title="Step type: $(step_type)"
		)
	end
	plot(
		plts...; layout=grid(2,2), size=(1200, 1200),
	)
end

# ╔═╡ 0c988fc5-9dd7-49dc-ad60-a7bbf8cb679b
let p = plot()
	for s in filter(!=(ref_step_type), step_type_list)
		scatter!(
			Ri_av_potts[ref_step_type], Ri_av_potts[s];
			label=string(s), 
		)
	end
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - $ref_step_type", 
		ylabel="<Ri> - other dynamics",
	)
end

# ╔═╡ 1127944b-02c4-4709-bca3-269dbd940a6c
md"""
## Distribution of average rates
"""

# ╔═╡ c8e238ed-b207-4daf-a1ca-4800606fc9c2
md"""
None of it really looks Gamma. 
"""

# ╔═╡ ca5b24f6-3125-41b0-818e-0bdbb2717e19
let 
	plts = map(step_type_list) do s
		bins = range(0, maximum(Ri_av_potts[s])*1.05, length=15)
		histogram(
			Ri_av_potts[s]; 
			bins, label="", lw=1, normalize=:pdf, 
		)
		# Gamma fit (automatically mean 1 with mle)
		G = fit(Gamma, Ri_av_potts[s])
		α = round(G.α; sigdigits=2)
		plot!(G; label="Γ fit - α=$α)", line=(:black, :dash), lw=3)
		plot!(
			xlabel="<Ri> - $s",
			xlim = (-0.025, 2.5),  
			legendfontsize=16,
		)
	end

	plot(
		plts..., 
		layout=grid(2,2), size=(1200, 1200),
	)
end

# ╔═╡ 0fe8884c-5c3e-4915-a182-5b44bc0b1ae2
md"""
## Distribution of context rates
"""

# ╔═╡ ea102f64-5737-49e4-b58d-719f6ed7be6e
let 
	plts = map(step_type_list) do s
		bins = range(0, maximum(Ri_context[s])*1.01, length=15)
		histogram(
			vec(Ri_context[s]); 
			bins, label="", lw=1, normalize=:pdf, 
		)
		# Gamma fit (automatically mean 1 with mle)
		G = fit(Gamma, vec(Ri_context[s]))
		α = round(G.α; sigdigits=2)
		plot!(G; label="Γ fit - α=$α)", line=(:black, :dash), lw=3)
		
		plot!(
			xlabel="<Ri> - $s",
			xlim = (-0.025, maximum(Ri_context[s])*1.2),  
			legendfontsize=16,
		)
	end

	plot(
		plts..., 
		layout=grid(2,2), size=(1200, 1200),
	)
end

# ╔═╡ c03bb8c3-0387-4593-8eee-dd30bb43133f
md"""
## Context rates vs average rates
"""

# ╔═╡ 2bd6cb78-3413-499b-8629-dedc16eed454
R_sequences = map(natural[1:100]) do seq
	R = sum(PottsEvolver.transition_rates(seq, potts, ref_step_type))
	R / Ω_potts[ref_step_type]
end

# ╔═╡ e9ec078e-354c-4bdc-91e0-869d36352863
let
	q1, q9 = quantile(R_sequences, [.1, .9])
	slow_seq_idx = argmin(i -> abs(R_sequences[i] - q1), 1:length(R_sequences))
	fast_seq_idx = argmin(i -> abs(R_sequences[i] - q9), 1:length(R_sequences))

	rft = ref_step_type
	## Option 1
	p1 = let 
		p = plot()
		markerstrokewidth = 0.
		alpha = .75
		scatter!(
			Ri_av_potts[rft], Ri_context[rft][:, slow_seq_idx];
			label="\"Slow\" context", color=:blue, markerstrokewidth, alpha, 
		)
		scatter!(
			Ri_av_potts[rft], Ri_context[rft][:, fast_seq_idx];
			label="\"Fast\" context", color=:red, markerstrokewidth, alpha,
		)
	end

	## Option 2
	ΔR = hcat(
		Ri_context[rft][:, slow_seq_idx] .- Ri_av_potts[rft], 
		Ri_context[rft][:, fast_seq_idx] .- Ri_av_potts[rft]
	)
	p2 = groupedbar(
		ΔR; 
		label=["\"Slow\" context" "\"Fast\" context"], 
		color=[:blue :red], lw=0., bar_width=.75, 
		size=(1200, 600), 
	)

	## Option 3
	p3 = plot()
	scatter!(
		Ri_context[rft][:, slow_seq_idx], Ri_context[rft][:, fast_seq_idx]
	)
	plot!(
		[extrema(Ri_av_potts[rft])...], [extrema(Ri_av_potts[rft])...];
		line=(:black, :dash), label="",
	)
	p3
end	

# ╔═╡ fd58a796-50b2-47bb-b969-8c844e7c2def
md"""
# Misc.
"""

# ╔═╡ 2465279d-18ec-47cc-968e-09a33885ce5e
let p = plot()
	xvals = range(1e-1, 5, length=1000)
	αvals = [.1,  .5, 1.0, 1.5, 2., 10.]
	pal = palette(:redsblues, length(αvals))
	for (i, α) in enumerate(αvals)
		G = Gamma(α, 1/α)
		plot!(xvals, pdf.(G, xvals), label="α=$α", color=pal[i])
	end
	plot!(
		# yscale=:log10,
		title="Zoo of Gamma distributions with mean one"
	)
end

# ╔═╡ ab7ff588-f802-46a4-83be-d7fff35c606b
Ri_profile_alt = let 
	Qav = mean(natural[1:1000]) do sequence
		PottsEvolver.transition_rates(sequence, profile, :gibbs)
	end
	sum(Qav, dims=1) |> vec
end

# ╔═╡ 3cffa5db-0f90-44c8-8c36-9deee170ed40
Ri_context_alt = let
	mapreduce(hcat, natural[1:500]) do sequence
		Q = PottsEvolver.transition_rates(sequence, potts, :glauber)
		sum(Q, dims=1)' / Ω_potts[:glauber]
	end
end

# ╔═╡ 9c72099f-18be-4c0e-939b-370208d4dd2c
let
	bins = range(0, maximum(Ri_context_alt)*1.01, length=25)
	histogram(
		vec(Ri_context_alt); 
		bins, label="", lw=1, normalize=:pdf, 
	)
	# Gamma fit (automatically mean 1 with mle)
	G = fit(Gamma, vec(Ri_context_alt))
	α = round(G.α; sigdigits=2)
	xvals = range(1e-2, maximum(bins), length=100)
	plot!(xvals, pdf.(G, xvals); label="Γ fit - α=$α)", line=(:black, :dash), lw=3)
	
	plot!(
		# xlabel="<Ri> - $s",
		xlim = (-0.025, maximum(Ri_context_alt)*1.2),  
		legendfontsize=16,
	)
end

# ╔═╡ Cell order:
# ╠═ebed16c6-beea-409e-8067-ed67305975e7
# ╠═a1b290a9-a952-4acf-956a-2241e9730400
# ╠═b9af6085-cdb1-46c3-9d42-63c71bbaa877
# ╠═d8a1ec10-685d-4c86-bcd5-6a977aac241b
# ╠═b0e0847d-024a-47ef-aa20-a7edc7b4cb47
# ╠═3a7bc981-0efc-46c6-93be-5021ad9ef69d
# ╟─9d25d84a-c2cd-465c-80e3-5463508c8326
# ╠═1bd2d553-e64b-4c1a-a505-d581be31060e
# ╠═56a9594f-972a-4d58-9d03-95a99d222b06
# ╠═402ffe96-835a-4763-98fd-22eff1077d35
# ╠═2549d0bf-4384-4aa0-acf4-90dae73f910d
# ╠═567ff032-9487-4621-a1d9-e36d01a13fd8
# ╠═f9c7e205-13b3-4a77-90c2-f647f128f69e
# ╠═dcddffad-a998-4b39-9441-42381d48bccf
# ╠═27d961a0-cb0d-4d84-9fda-9d66b689e541
# ╠═031d6bd3-209c-4eb3-a288-6fac831785d9
# ╠═c69bfeb0-67ae-484d-b105-07ed9aa7a06a
# ╟─e8b70a0b-5bce-41cf-abea-905b8b624be0
# ╟─b65bff6e-965f-4086-b745-c5409e47f72c
# ╟─0e73d18c-e5c1-4ebe-babd-f9f19ed72ff3
# ╟─bf98a795-b4b8-47e0-ac8f-cf6f54283921
# ╠═196199ac-d6e7-4dd0-a4e0-74e9bd8a3792
# ╠═af7ab796-6555-4abc-9d16-d296cb9545f3
# ╠═7ef084c9-909f-4d94-844e-8e692e25182e
# ╠═02ca3e84-6f8e-4df9-9347-f77c6e956200
# ╟─f4884a56-73e6-4c22-88d5-0501a3a9b4e5
# ╟─e1c17cdc-7f97-4982-83e1-8b476ae7b76d
# ╟─e54af0b4-608a-4f83-a66d-4b8397ab7ace
# ╠═cedc6f57-b036-4f61-9bda-588122617c65
# ╠═7a8d060a-8d1f-460f-bf4a-ba2a93c7d669
# ╠═b8d64acb-4f55-42df-bfbe-2494e93ee243
# ╟─f9395df2-aa06-4280-aaa9-1e2d00e187f2
# ╟─37cb78d1-22a7-4f2e-a4f0-899d1de5ac82
# ╟─c329814c-4f75-476c-b7d3-2221811d4040
# ╠═0c988fc5-9dd7-49dc-ad60-a7bbf8cb679b
# ╟─1127944b-02c4-4709-bca3-269dbd940a6c
# ╟─c8e238ed-b207-4daf-a1ca-4800606fc9c2
# ╠═ca5b24f6-3125-41b0-818e-0bdbb2717e19
# ╟─0fe8884c-5c3e-4915-a182-5b44bc0b1ae2
# ╠═ea102f64-5737-49e4-b58d-719f6ed7be6e
# ╟─c03bb8c3-0387-4593-8eee-dd30bb43133f
# ╠═2bd6cb78-3413-499b-8629-dedc16eed454
# ╠═e9ec078e-354c-4bdc-91e0-869d36352863
# ╟─fd58a796-50b2-47bb-b969-8c844e7c2def
# ╟─2465279d-18ec-47cc-968e-09a33885ce5e
# ╠═ab7ff588-f802-46a4-83be-d7fff35c606b
# ╠═3cffa5db-0f90-44c8-8c36-9deee170ed40
# ╠═9c72099f-18be-4c0e-939b-370208d4dd2c

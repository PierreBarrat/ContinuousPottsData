### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ 95775e6d-c364-472d-8162-2447d0ba88f3
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 82ec52f0-d233-4a30-ac51-84733098bd8d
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

# ╔═╡ 6d99a29e-d2e4-42c8-89df-f2b2164e2a14
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ fb358300-29f6-4ebc-ab03-07dfa59e00dd
md"""
### Note

This uses "rates" that depend on the context but not on the state at site $i$, that is 

$$R_i(\mathbf{a}) = \sum_a p_i(a \vert a_{-i}) \sum_{b\neq a} Q_{ab}.$$

These rates are never actually used inside the simulation. I could try the same things for the rates that depend also on $a_i$. 
"""

# ╔═╡ dec0a127-f2a1-4a03-9e3e-534aef6d7d7f
md"""
To do

- some sites have wide $R_i(\mathbf{a})$ distribution  (accross contexts $\mathbf{a}$) but in a quite symetric/"gaussian" way. 
  Others seem to have very low $R_i$ in most contexts, but very high one in some unfrequent contexts. Often the special contexts are high in energy but not always (PF00072, look at $i=2, 6$) 
"""

# ╔═╡ 061ebfe2-3f7c-440e-81e0-c3f71e9d3775
PlutoUI.TableOfContents()

# ╔═╡ c6c50890-d0d4-4521-876c-d322ed5b16ca
md"# Setup"

# ╔═╡ 1d0fa7bf-f71b-4c0b-9f6f-d5bd868aa380
Plots.default(; pubfig(18)...)

# ╔═╡ 17f01165-2b86-4259-9e85-6907bfa1594c
ref_families = CP.ref_families;

# ╔═╡ a530acb2-71bf-48c6-ab7c-9b0558404b62
begin
	family = "PF00072"
	step_type = :glauber
end

# ╔═╡ 7861a4b5-acbf-4d63-853a-0be5ccb6e497
profile = CP.load_model(family=(family, "profile"))

# ╔═╡ dd27f807-f11e-48ca-b68c-fe61498e4636
potts = let
	potts = CP.load_model(family=(family, "potts"))
	# potts.J[:, :, 1, :] .= 0. # for testing
	potts
end

# ╔═╡ a7088ffe-80c2-4bdd-bd03-39ab79c83384
(;L, q) = size(potts)

# ╔═╡ e2d44817-6a7a-4b8b-aa93-e4b4f0f739fd


# ╔═╡ a2197a04-95dd-4a4a-aab4-5705af86b481
rate_scale_potts, rate_scale_profile = let
	dat = ref_families[family]
	Rpotts = dat["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
	Rprofile = dat["profile"]["av_sub_rate_model"]["aa"][string(step_type)]
	Rpotts/L, Rprofile/L
end

# ╔═╡ ff2c384c-2bd2-435f-9b37-eb0ef6f18b6d
# ╠═╡ show_logs = false
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:discrete,
		step_type=:gibbs,
		Teq=100*L,
		burnin=5000*L,
	)
	mcmc_sample(
		potts, 1000, params; 
		init=:random_aa, progress_meter=false, alignment_output=false
	).sequences
end

# ╔═╡ 322e15ac-c018-4768-ab63-2e72617f96ed
eq_energies = map(s -> energy(s, potts), eq_sample)

# ╔═╡ 12c9791a-6584-449d-8764-8d5a8baf0832
md"""
# Idea
"""

# ╔═╡ e5e79aed-3406-4d46-8ea2-4add2e03f556
md"""
For a sequence $\mathbf{a}$ and site $i$, I define the context-dependent substitution rate at $i$: 

$$\begin{align}
R_i(\mathbf{a}) &= \sum_a p_i(a \vert a_{-i}) \sum_{b\neq a} Q_{ab}.\\
\end{align}$$

For the profile model, this does not depend on the sequence as $p_i(a \vert a_{-i}) = \pi_i(a)$, so we have $R_i^{prof}(\mathbf{a}) = R_i^{prof}$. 

First, I want to check whether $\langle R^{potts}_i(\mathbf{a}) \rangle \simeq R_i^{prof}$, where the average is over the equilibrium distribution.  

In a second step, I want to compute the distribution of $R_i(\mathbf{a})$ and compare its width around the average. This should define the context-dependence of a site. 
Then, I could plot sites in a plane 

$$\langle R^{potts}_i(\mathbf{a}) \rangle, \text{Var}(R^{potts}_i(\mathbf{a}))$$
to try to classify them as epistatic/conserved. 

Finally, I can transform the equilibrium sequences 

$$\mathbf{a}=(a_1, \ldots, a_L) \rightarrow (R_1(\mathbf{a}, \ldots, R_L(\mathbf{a}))$$
and do a PCA in this new space? 
"""

# ╔═╡ 39a504c7-7c99-4ae5-afca-52ad01927c1d
md"""
## Caveat

 $R_i(\mathbf{a})$ has no direct link with an actual transition rate. For instance, we do not have that 

$$\sum_i R_i(\mathbf{a}) = R_\mathbf{a} = \sum_{i, b} Q_{ib}(\mathbf{a}).$$
This would be true if we would have defined 

$$R_i(\mathbf{a}) = \sum_{b} Q_{ib}(\mathbf{a}),$$
that is the rate at which site $i$ mutates in context $\mathbf{a}$, **taking into account** the current state $a_i$. 

In the above definition of $R_i$, I average $a_i$ away, that is I look at the context but not at the current state of the position under study. This is desirable in the sense that $R_i$ for the profile is constant. However, we lose the direct interpretation as a rate.

*Note*: I could rename $R$ to something else...
"""

# ╔═╡ f5a1a488-fc4b-4c7a-9e23-e04cc2c9f0d8
md"""
# Results
"""

# ╔═╡ a62cb0df-3520-47d9-a790-9c563c751df2
md"""
## Average $R_i$ for Potts
"""

# ╔═╡ 74fbdf66-1bc3-46ca-ada0-b1257486203a
md"""
## Standard deviation of $R_i$ in different backgrounds
"""

# ╔═╡ 4be1561e-16fb-4ff1-b5fc-05aa427daf33
md"""
It is probably useful to scale: I define 

$$R(\mathbf{a}) = \frac{1}{L}\sum_{i} R_i(\mathbf{a})$$
as the average site-substitution rate, and consider as a new variable

$$\tilde{R}_i(\mathbf{a}) = \frac{R_i(\mathbf{a})}{R(\mathbf{a})}.$$

This represents the rate of $i$ in sequence $\mathbf{a}$ relative to the rates of all other sites. It thus takes away the effect that is due to the sequence overall being more mutable. 
This is what I want (I think) because I intend to measure how "epistatic" a site is.
"""

# ╔═╡ 011a6366-6281-46c0-8e9c-1277fa723a71
density(eq_energies)

# ╔═╡ 9e6e8215-9231-43e7-832f-8bc98ac96a19
md"""
## Notes on the rescaling operation
"""

# ╔═╡ 6b1d7027-9d0f-48d8-8cf6-1aae0b82ccae
md"""
# Utils
"""

# ╔═╡ 700b1d4c-8800-409b-a8f8-571e954d23c6
function sequence_substitution_rate(sequence, model, step_type)
	Q = PottsEvolver.transition_rates(sequence, model, step_type)
	return sum(Q)
end

# ╔═╡ 54ad4a99-b41b-48b7-b751-093ca4a2b9c8
R_sequences_potts = map(eq_sample) do s
	sequence_substitution_rate(s, potts, step_type)
end / rate_scale_potts

# ╔═╡ f064896d-6c1d-41e1-8360-75f3bb88ae27
function softmax_mat!(H)
	for (c, x) in enumerate(eachcol(H))
	    max_val = maximum(x)
	    exp_x = exp.(x .- max_val)
	    H[:, c] .= exp_x / sum(exp_x)
	end
	return H
end

# ╔═╡ dea0d2f6-0ff8-4a65-b742-858182dbeb7e
π_profile = softmax_mat!(copy(profile.h));

# ╔═╡ cd9ea98d-6b83-439c-b1b8-bffa94937b69
function context_dependence_probability(sequence, potts)
	(; L, q) = size(potts)
	H = copy(potts.h)
	for i in 1:L, a in 1:q
		H[a, i] += sum(1:L) do j
			b = sequence[j]
			potts.J[a, b, i, j]
		end
	end
	return softmax_mat!(H)
end

# ╔═╡ f30c0231-162a-4a79-b6c5-cb1f6a27f23f
compute_Ri_gibbs(π) = 1 - sum(x -> x^2, π)

# ╔═╡ ccb1e8d1-f411-4ece-8f68-2fb56bc63ba6
function compute_Ri_glauber(π)
	R = 0
	for a in 1:q, b in Iterators.filter(!=(a), 1:q)
		R += π[b]*π[a]/(π[a]+π[b])
	end
	return R
end

# ╔═╡ 7bec91c0-7f32-490d-a5b0-31f97d053cf6
function compute_Ri(sequence, potts, step_type)	
	(; L) = size(potts)
	p = context_dependence_probability(sequence, potts)
	return if step_type == :gibbs
		map(i -> compute_Ri_gibbs(p[:, i]), 1:L)
	elseif step_type == :glauber
		map(i -> compute_Ri_glauber(p[:, i]), 1:L)
	else
		error("Only handles gibbs and glauber for now")
	end
end

# ╔═╡ 5e6bf63a-a328-4708-b667-ddf9ec2e488b
Ri_potts = mapreduce(hcat, eq_sample) do s 
	compute_Ri(s, potts, step_type) / rate_scale_potts
end;

# ╔═╡ 2e801313-0e7d-4356-854b-ea56a910795c
Ri_potts_av = vec(mean(Ri_potts, dims=2))

# ╔═╡ 0e36ffef-2d50-447f-8d14-33030c8b953a
sortperm(Ri_potts_av)

# ╔═╡ 5bd04824-f9a1-4238-8373-9dddcd97ff7d
Ri_potts_av[100]

# ╔═╡ 8cdacd51-d1cf-42f2-9768-43537523c196
Ri_potts_scaled = mapreduce(hcat, eachcol(Ri_potts)) do Ri
	Ri / mean(Ri)
end;

# ╔═╡ d07c94e6-daad-4770-af5c-7db784af6dd7
Ri_potts_std_scaled = map(i -> std(Ri_potts_scaled[i, :]), 1:L)

# ╔═╡ fb33204c-1a75-4183-9d82-8dd916943cf4
scatter(eq_energies, Ri_potts_scaled[100,:])

# ╔═╡ febcca86-b010-4d50-8ec4-1d1349d87213
Ri_potts_std = map(i -> std(Ri_potts[i, :]), 1:L)

# ╔═╡ 02724405-3d22-49c2-8a32-d8d984d86073
let p = plot()
	scatter(
		Ri_potts_av, Ri_potts_std, label=""
	)
	plot!(
		xlabel="<Ri(a)> - Potts",
		ylabel="Std(Ri(a)) - Potts"
	)
end

# ╔═╡ 8f440814-4a9a-4a6a-85a4-dc5ca96fcbf3
Ri_potts_std[100]

# ╔═╡ f6fd76da-7632-48f2-bf92-05b2b546709c
let
	density(Ri_potts_std, label="Unscaled")
	density!(Ri_potts_std_scaled, label="Scaled")
end

# ╔═╡ 9ecfcf9a-120f-4fcf-89ad-f59ad863606f
let
	scatter(Ri_potts_std, Ri_potts_std_scaled, label="")
	plot!(
		xlabel="σ(Ri) - unscaled",
		ylabel="σ(R0) - scaled",
		title="One dot per position",
	)
end

# ╔═╡ b8c1bdf3-54ce-4a43-b4ef-92277595852e
sort(Ri_potts[100,:])

# ╔═╡ 8b81cdfc-c025-4199-996a-2f6eb0fd5883
let
	# Rescaling the average rates or not
	# here we see that with rescaling, we remove some of the correlation between the rate of site i and the rate of the sequence. 
	i = 70
	R_sequence_potts = vec(mean(Ri_potts, dims=1)) # the sequence rate
	C_unscaled = round(cor(R_sequence_potts, Ri_potts[i, :]); sigdigits=2)
	scatter(
		R_sequence_potts, Ri_potts[i, :]; 
		label="unscaled - cor=$(C_unscaled)", marker=(stroke(0), 7, .75)
	)

	C_scaled = round(cor(R_sequence_potts, Ri_potts_scaled[i, :]); sigdigits=2)
	scatter!(
		R_sequence_potts, Ri_potts_scaled[i, :]; 
		label="scaled - cor=$(C_scaled)", marker=(stroke(0), 7, .75)
	)

	plot!(
		xlabel="R(a)",
		ylabel="Ri(a)",
		title="One dot: one eq. sequence - i=$i"
	)
end

# ╔═╡ 51cfb6ee-bb2f-490d-989d-7636c6a17e92
function compute_Ri_profile(π, i, step_type)
	return if step_type == :glauber
		compute_Ri_glauber(π[:, i])
	elseif step_type == :gibbs
		compute_Ri_gibbs(π[:, i])
	else
		error("Only handles gibbs and glauber for now")
	end
end

# ╔═╡ 414d8d11-a72f-4535-b7ff-c12876aa9314
Ri_profile = map(1:L) do i 
	compute_Ri_profile(π_profile, i, step_type) / rate_scale_profile
end

# ╔═╡ c5509725-f626-4742-81b7-7f32fcae22bf
let p = plot()
	scatter!(Ri_profile, Ri_potts_av, label="")
	plot!([1e-2, 2], [1e-2, 2], label="", line=(:black, :dash))
	plot!(
		xlabel="<Ri(s)> - potts",
		ylabel="Ri - profile",
		title="Average site rates are correlated"
	)
end

# ╔═╡ d55c3ece-6372-442e-8cbc-601cd6261ba9
function normalize!(x)
	Z = sum(x)
	x .= x/Z
	return x
end

# ╔═╡ Cell order:
# ╟─fb358300-29f6-4ebc-ab03-07dfa59e00dd
# ╟─dec0a127-f2a1-4a03-9e3e-534aef6d7d7f
# ╠═95775e6d-c364-472d-8162-2447d0ba88f3
# ╠═82ec52f0-d233-4a30-ac51-84733098bd8d
# ╠═061ebfe2-3f7c-440e-81e0-c3f71e9d3775
# ╠═c6c50890-d0d4-4521-876c-d322ed5b16ca
# ╠═6d99a29e-d2e4-42c8-89df-f2b2164e2a14
# ╠═1d0fa7bf-f71b-4c0b-9f6f-d5bd868aa380
# ╠═17f01165-2b86-4259-9e85-6907bfa1594c
# ╠═a530acb2-71bf-48c6-ab7c-9b0558404b62
# ╠═7861a4b5-acbf-4d63-853a-0be5ccb6e497
# ╠═dd27f807-f11e-48ca-b68c-fe61498e4636
# ╠═a7088ffe-80c2-4bdd-bd03-39ab79c83384
# ╠═e2d44817-6a7a-4b8b-aa93-e4b4f0f739fd
# ╠═a2197a04-95dd-4a4a-aab4-5705af86b481
# ╠═dea0d2f6-0ff8-4a65-b742-858182dbeb7e
# ╠═ff2c384c-2bd2-435f-9b37-eb0ef6f18b6d
# ╠═322e15ac-c018-4768-ab63-2e72617f96ed
# ╠═54ad4a99-b41b-48b7-b751-093ca4a2b9c8
# ╟─12c9791a-6584-449d-8764-8d5a8baf0832
# ╟─e5e79aed-3406-4d46-8ea2-4add2e03f556
# ╟─39a504c7-7c99-4ae5-afca-52ad01927c1d
# ╟─f5a1a488-fc4b-4c7a-9e23-e04cc2c9f0d8
# ╠═414d8d11-a72f-4535-b7ff-c12876aa9314
# ╠═5e6bf63a-a328-4708-b667-ddf9ec2e488b
# ╟─a62cb0df-3520-47d9-a790-9c563c751df2
# ╠═2e801313-0e7d-4356-854b-ea56a910795c
# ╟─c5509725-f626-4742-81b7-7f32fcae22bf
# ╟─74fbdf66-1bc3-46ca-ada0-b1257486203a
# ╟─4be1561e-16fb-4ff1-b5fc-05aa427daf33
# ╠═8cdacd51-d1cf-42f2-9768-43537523c196
# ╠═febcca86-b010-4d50-8ec4-1d1349d87213
# ╠═d07c94e6-daad-4770-af5c-7db784af6dd7
# ╠═02724405-3d22-49c2-8a32-d8d984d86073
# ╠═0e36ffef-2d50-447f-8d14-33030c8b953a
# ╠═8f440814-4a9a-4a6a-85a4-dc5ca96fcbf3
# ╠═5bd04824-f9a1-4238-8373-9dddcd97ff7d
# ╠═b8c1bdf3-54ce-4a43-b4ef-92277595852e
# ╠═fb33204c-1a75-4183-9d82-8dd916943cf4
# ╠═011a6366-6281-46c0-8e9c-1277fa723a71
# ╟─9e6e8215-9231-43e7-832f-8bc98ac96a19
# ╠═f6fd76da-7632-48f2-bf92-05b2b546709c
# ╟─9ecfcf9a-120f-4fcf-89ad-f59ad863606f
# ╠═8b81cdfc-c025-4199-996a-2f6eb0fd5883
# ╟─6b1d7027-9d0f-48d8-8cf6-1aae0b82ccae
# ╠═700b1d4c-8800-409b-a8f8-571e954d23c6
# ╠═7bec91c0-7f32-490d-a5b0-31f97d053cf6
# ╠═cd9ea98d-6b83-439c-b1b8-bffa94937b69
# ╠═f064896d-6c1d-41e1-8360-75f3bb88ae27
# ╠═51cfb6ee-bb2f-490d-989d-7636c6a17e92
# ╠═f30c0231-162a-4a79-b6c5-cb1f6a27f23f
# ╠═ccb1e8d1-f411-4ece-8f68-2fb56bc63ba6
# ╠═d55c3ece-6372-442e-8cbc-601cd6261ba9

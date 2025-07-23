### A Pluto.jl notebook ###
# v0.20.13

using Markdown
using InteractiveUtils

# ╔═╡ 87b51350-bf6c-4c12-8045-f2ad061b8c9d
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 776353d7-ba3e-4657-ad2f-99baa2df1f1e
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

# ╔═╡ 0ddc8103-d646-45c9-a099-add4c6c1461c
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 25a6d8e1-a9de-44cc-b96f-ece1c065bcc4
PlutoUI.TableOfContents()

# ╔═╡ 54027d2b-ec1e-4482-840b-3889939c291c
md"# Setup"

# ╔═╡ 877d7b35-c05e-40ba-bb9a-91cb5b0ed4e7
Plots.default(; pubfig(18)...)

# ╔═╡ b906246a-2267-40f2-8a06-54dcdfd27f6b
ref_families = CP.ref_families;

# ╔═╡ b38b9f21-847e-4ecd-b74d-bd927e172737
begin
	step_type = :gibbs
	aa_or_cod = "aa"
end

# ╔═╡ 3dff80ae-47dd-4133-bb9a-2e0df8460cf3
begin
	fam = "PF00072"
	profile = CP.load_model(family=(fam, "profile"))
	(; L) = size(profile)
	Rmodel = ref_families[fam]["profile"]["av_sub_rate_model"][aa_or_cod][string(step_type)]
end

# ╔═╡ ff759395-c888-4076-a748-8014599519c8
random_s0 = aa_or_cod == "aa" ? AASequence(L) : CodonSequence(L);

# ╔═╡ 0d10a025-9044-475d-9609-cc412eb089eb
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:continuous,
		step_type,
		Teq=10,
		burnin=250,
		substitution_rate=Rmodel,
	)
	mcmc_sample(
		profile, 1000, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	)
end

# ╔═╡ cf328564-97c2-41a4-ab08-196fc986413d
energies_eq = map(s -> energy(s, profile), eq_sample.sequences)

# ╔═╡ e838adef-e63c-442b-bb27-eda7746abf1e
md"""
# Theory: summary
"""

# ╔═╡ 97690992-c1ec-4755-95bc-5cb59dd60eaf
md"""
## Site-specific rate

The site-specific (non-normalized) substitution rate between two states is 
$$Q_{ab}^i = \pi_i(b).$$

The site-specific average substitution rate is therefore

$$R_i = \left\langle \sum_{b\neq a} Q^i_{ab} \right\rangle_{\pi_i}$$
where the average runs over $a$. This can be computed exactly: 

$$\begin{align}
R_i &= \left\langle 1 - \pi_i(a) \right\rangle_{\pi_i}\\
&= 1 - \sum_a \pi_i(a)^2\\
&= 1 - G_i,
\end{align}$$
where we define

$$G_i = \sum_a \pi_i(a)^2.$$
 $G_i$ is high for conserved sites, and equal to $q^{-1}$ for a completely neutral site. 
"""

# ╔═╡ 36b962d6-21d8-4415-9242-4edfb3d21faa
md"""
## Sequence substitution rate

We define 

$$\tilde{R}_\mathbf{a} = \sum_{\mathbf{b}\neq\mathbf{a}} \tilde{Q}_{\mathbf{a}\mathbf{b}}$$
the total rate of substitution from $\mathbf{a}$. It can also be computed: 

$$\begin{align}
\tilde{R}_\mathbf{a} &= \sum_i \sum_{b\neq a_i} Q^i_{a_i b}\\
&= \sum_i (1 - \pi_i(a_i)).
\end{align}$$
"""

# ╔═╡ f182d102-effe-4e2e-8431-9f3b7aff043a
md"""
## Average global substitution rate

Sites are independent. We therefore have

$$\tilde{R} = \sum_i R_i = L - \sum_i G_i.$$
"""

# ╔═╡ b59c6ecd-7ea9-4c8a-985d-99513a9c2b06
md"""
# Figures
"""

# ╔═╡ 54fdf6f9-e2c8-4ff8-8610-68590e171e53
md"""
## `Rmodel`: theory vs measured
"""

# ╔═╡ 7ca80aba-e28b-4d08-833e-a27d18c92af9
md"""
## Sequence substitution rates
"""

# ╔═╡ 76673baa-20e1-45c9-85e2-fda1d51d0bb2
md"""
The two arrays below are visibly identical, so the theory is ok. 
"""

# ╔═╡ e83e9c2c-f5ce-4e2b-bfea-bb0786f26d54
R_seq_observed = map(eq_sample.sequences) do s
	Q = PottsEvolver.transition_rates(s, profile, step_type)
	sum(Q) / Rmodel * L
end

# ╔═╡ 1db186a8-9236-49f2-962f-59939e962dd9
md"""
## Site-specific rates
"""

# ╔═╡ 20131b04-f619-40d7-9ef7-ba7d5c6532fc
Ri_observed = mean(eq_sample.sequences) do s
	Q = PottsEvolver.transition_rates(s, profile, step_type)
	vec(sum(Q, dims=1))
end/Rmodel*L

# ╔═╡ 13c4166a-12d3-475c-84ac-1ed0e2b9d444
md"""
# Checks
"""

# ╔═╡ 406389fa-7f4c-4da0-a6d8-29983a591778
md"""
# Utils
"""

# ╔═╡ 86b17c97-fa12-4607-82f9-c29ec8c185f7


# ╔═╡ 0ca881d0-6bff-43fe-bab8-cd109a4f285a
function normalize!(x)
	Z = sum(x)
	x .= x/Z
	return x
end

# ╔═╡ 6e94830b-32b5-4051-9b5f-96bcc0f18d9c
π = let
	(;L, q) = size(profile)
	π = zeros(Float64, q, L)
	for i in 1:L
		π[:, i] .= normalize!(exp.(profile.h[:, i]))
	end
	π
end

# ╔═╡ 2903ee37-ef66-416f-a893-9269c152f7de
G = map(1:L) do i
	sum(x -> x^2, π[:, i])
end

# ╔═╡ bcc81fb5-f80a-44ed-a110-bb8246305c36
histogram(1 .- G, bins=range(0, 1, length=10))

# ╔═╡ e62e5890-ed07-404b-bdb2-fafec385f468
let 
	Rtheory = L - sum(G)
	@info (; Rmodel, Rtheory)
end;

# ╔═╡ b42a75f4-d183-4776-9697-cd8246b9160e
Ri_theory = (1 .- G)/Rmodel*L

# ╔═╡ 735b3941-d27d-4192-81e7-f780779fa293
let p = plot()
	scatter!(Ri_theory, Ri_observed, label="")
	plot!(
		xlabel="Ri - theory",
		ylabel="Ri - observed",
	)
end

# ╔═╡ 541684c2-8cd8-476c-a5bd-5741a9e84c81
let p = plot()
	# Gamma fit
	# we expect a/b = <r> (=R)
	G = fit(Gamma, Ri_theory)
	(α, θ) = params(G)
	a, b = round(α, sigdigits=3), round(1/θ, sigdigits=3)

	# Plot
	rvals = range(0, 4, length=100)
	histogram!(
		Ri_theory, normalize=:pdf;
		bins=range(0, 4, length=25), label="", linewidth=0.5,
	)
	vline!([mean(Ri_theory)], line=(:black, :dash), label="")
	plot!(
		rvals, [pdf(G, r) for r in rvals];
		line=(:black, 2), label="Γ(a=$a, b=$b)",
	)

	plot!(
		xlabel="Site-specific sub. rate",
		ylabel="pdf",
		title="Site specific rates - Gamma distribution"
	)
end

# ╔═╡ 7ee6b4ae-ecb5-408d-8e76-75ab0a150c07
Rglaub = map(1:L) do i
	R = 0.
	for a in 1:21, b in filter(!=(a), 1:21)
		R += π[a, i]*π[b, i] / (π[a, i] + π[b, i])
	end
	R
end

# ╔═╡ 0b3a9114-f8fc-4a8b-b1dc-0b7011b58b33
histogram(Rglaub, bins=range(0, 8, length=10))

# ╔═╡ f6b712a9-a84b-4ca2-b00e-73a5eee4a111
map(maximum, eachcol(π)) |> sortperm

# ╔═╡ a80905e1-a1c1-4a75-a240-a48c7a00a5c9
map(maximum, eachcol(π)) |> sort

# ╔═╡ f35062a4-9b26-486f-8647-3a026d00d64e
R_seq_theory = map(eq_sample.sequences) do s
	sum(i -> (1-π[s[i], i]), 1:L) / Rmodel * L
end

# ╔═╡ 2f0fc43e-585c-42c0-a80c-9a82b9b8c581
let p = plot()
	density!(R_seq_theory, label="")
	plot!(
		xlabel="R (sequence)",
		title="Distribution of sequence specific rates"
	)
end

# ╔═╡ 8aaa9ee0-576f-434b-8216-2df22168b2f6
let p = plot()
	f1 = site_specific_frequencies(Alignment(eq_sample.sequences))
	scatter!(vec(π), vec(f1), label="")
	plot!(
		xlabel="π", 
		ylabel="f1 (sample)",
		title="Check: site specific frequencies"
	)
end

# ╔═╡ Cell order:
# ╠═87b51350-bf6c-4c12-8045-f2ad061b8c9d
# ╠═776353d7-ba3e-4657-ad2f-99baa2df1f1e
# ╠═25a6d8e1-a9de-44cc-b96f-ece1c065bcc4
# ╟─54027d2b-ec1e-4482-840b-3889939c291c
# ╠═0ddc8103-d646-45c9-a099-add4c6c1461c
# ╠═877d7b35-c05e-40ba-bb9a-91cb5b0ed4e7
# ╠═b906246a-2267-40f2-8a06-54dcdfd27f6b
# ╠═b38b9f21-847e-4ecd-b74d-bd927e172737
# ╠═3dff80ae-47dd-4133-bb9a-2e0df8460cf3
# ╟─6e94830b-32b5-4051-9b5f-96bcc0f18d9c
# ╠═ff759395-c888-4076-a748-8014599519c8
# ╠═0d10a025-9044-475d-9609-cc412eb089eb
# ╠═cf328564-97c2-41a4-ab08-196fc986413d
# ╟─e838adef-e63c-442b-bb27-eda7746abf1e
# ╟─97690992-c1ec-4755-95bc-5cb59dd60eaf
# ╟─36b962d6-21d8-4415-9242-4edfb3d21faa
# ╟─f182d102-effe-4e2e-8431-9f3b7aff043a
# ╟─b59c6ecd-7ea9-4c8a-985d-99513a9c2b06
# ╟─54fdf6f9-e2c8-4ff8-8610-68590e171e53
# ╠═2903ee37-ef66-416f-a893-9269c152f7de
# ╠═7ee6b4ae-ecb5-408d-8e76-75ab0a150c07
# ╠═bcc81fb5-f80a-44ed-a110-bb8246305c36
# ╠═f6b712a9-a84b-4ca2-b00e-73a5eee4a111
# ╠═a80905e1-a1c1-4a75-a240-a48c7a00a5c9
# ╠═0b3a9114-f8fc-4a8b-b1dc-0b7011b58b33
# ╠═e62e5890-ed07-404b-bdb2-fafec385f468
# ╟─7ca80aba-e28b-4d08-833e-a27d18c92af9
# ╟─76673baa-20e1-45c9-85e2-fda1d51d0bb2
# ╠═e83e9c2c-f5ce-4e2b-bfea-bb0786f26d54
# ╠═f35062a4-9b26-486f-8647-3a026d00d64e
# ╟─2f0fc43e-585c-42c0-a80c-9a82b9b8c581
# ╟─1db186a8-9236-49f2-962f-59939e962dd9
# ╠═b42a75f4-d183-4776-9697-cd8246b9160e
# ╠═20131b04-f619-40d7-9ef7-ba7d5c6532fc
# ╠═735b3941-d27d-4192-81e7-f780779fa293
# ╠═541684c2-8cd8-476c-a5bd-5741a9e84c81
# ╟─13c4166a-12d3-475c-84ac-1ed0e2b9d444
# ╟─8aaa9ee0-576f-434b-8216-2df22168b2f6
# ╟─406389fa-7f4c-4da0-a6d8-29983a591778
# ╠═86b17c97-fa12-4607-82f9-c29ec8c185f7
# ╠═0ca881d0-6bff-43fe-bab8-cd109a4f285a

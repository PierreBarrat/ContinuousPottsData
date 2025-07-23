### A Pluto.jl notebook ###
# v0.20.13

using Markdown
using InteractiveUtils

# ╔═╡ 1a746c08-b01d-4297-a472-5ecc5115a818
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 79259294-9a90-48f2-a4a5-74d0d002ca0c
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

# ╔═╡ 8ae598ca-4459-4ff6-b106-e9306dbd102c
PlutoUI.TableOfContents()

# ╔═╡ 29168bf4-bc36-46d1-ba82-c48d98c0a544
mm = Plots.PlotMeasures.mm

# ╔═╡ 952f6304-edc6-406a-a2a0-2d4dba9c0a6e
md"# Setup"

# ╔═╡ 739ebb17-cb0f-485d-b4e6-d866d0d0ac86
ref_families = CP.ref_families;

# ╔═╡ e0637c8a-a2f7-4702-8391-5fcc5180a5de
begin
	family = "PF00072"
	step_type = :glauber
end

# ╔═╡ 841eb864-3d38-41aa-b72b-d142c72572e0
profile = CP.load_model(family=(family, "profile"))

# ╔═╡ fe516a5d-2baa-4438-bada-0686a1526bba
potts = let
	potts = CP.load_model(family=(family, "potts"))
	PottsEvolver.set_gauge!(potts)
	# potts.J[:, :, 1, :] .= 0. # for testing
	potts
end

# ╔═╡ b5e40f1f-8e45-4c9d-a482-6ef9c4039b5a
(;L, q) = size(potts)

# ╔═╡ 5b383f7a-2282-4e45-ab1a-6f8271470a43
rate_scale_potts, rate_scale_profile = let
	dat = ref_families[family]
	Rpotts = dat["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
	Rprofile = dat["profile"]["av_sub_rate_model"]["aa"][string(step_type)]
	Rpotts/L, Rprofile/L
end

# ╔═╡ d8657e94-eebf-484d-a64a-a5cf479727fc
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

# ╔═╡ 53c7932e-2741-4101-83da-a2c544abad6c
eq_energies = map(s -> energy(s, potts), eq_sample);

# ╔═╡ 1d1596b6-7a1e-432f-891d-4e56f87117e2
md"""
# Average rates
"""

# ╔═╡ 61037b0f-a686-400b-83cb-ffbf108f9953
md"""
This uses "rates" that are averaged using the equilibrium distribution, that is 

$$R_i = \sum_{\mathbf{a}} P(\mathbf{a}) \sum_{b\neq a_i} Q_{a_i i}.$$

In a `G4` model, these should be Gamma distributed. For a profile model, $R_i=\mu_i$ where the transition probability matrix is $e^{\mu_i t Q^i}$ and $Q^i$ is normalized to $1$.
The question is: 
- are those Gamma distributed for the profile/potts model
- how correlated are they in the two models? 
"""

# ╔═╡ 34291103-230a-4342-94a5-f0126397025a
md"""
## Correlation between profile and potts
"""

# ╔═╡ fbd83142-6a05-410c-bdaf-3eed148cc8ae
md"""
## Distribution of rates
"""

# ╔═╡ 492f6485-bc41-4042-a11d-f92f9c16b676
md"""
# Context rates
"""

# ╔═╡ cdbb32ec-b570-4c9f-bcee-7f08b5369b99
md"""
This uses "rates" that depend on the context but not on the state at site $i$, that is 

$$R_i(\mathbf{a}) = \sum_a p_i(a \vert a_{-i}) \sum_{b\neq a} Q_{ab}.$$

For the profile, these are the same as the average rates. For Potts, they are different.
"""

# ╔═╡ d57c6769-e160-4ec1-87a3-e40259f497b0
md"""
## Distribution
"""

# ╔═╡ 3e641f43-091e-4269-b547-8e84003658b9
md"""
## Correlation with profile
"""

# ╔═╡ b3661579-d5c2-4b8f-b615-54301c23d7d2
md"""
# PCA
"""

# ╔═╡ 57075b84-e6e7-42c2-b0a9-651dec06bc50
special_sequences = 1:100:1000 # some eq. sequences

# ╔═╡ 5d1e47ce-107c-46d6-a68c-856bb5c62c75
md"""
### Sectors?
"""

# ╔═╡ 54045efa-1089-4c4c-abf1-8c934aaab9da
threshold = .15

# ╔═╡ 3a18eb4a-478d-4e2b-9a6d-b13fb281bcac
md"""
### Sequence-level PCA for comparison
"""

# ╔═╡ 9bb8f187-c282-4bfa-9586-c4a73e6c5753
eq_sample_onehot = @chain eq_sample begin
	Alignment
	BioSequenceMappings.onehot
	_.data
	reshape(q*L, :)
end;

# ╔═╡ f8730097-3cda-480a-9ece-f4f92c55563d
pca_potts_sequences = fit(PCA, eq_sample_onehot; maxoutdim=10);

# ╔═╡ 5d5a13ea-2c2b-441f-8f62-8d11e3da1ceb
let p = plot()
	pc1, pc2, pc3, pc4 = eachrow(predict(pca_potts_sequences, eq_sample_onehot))
	scatter!(pc1, pc2, zcolor=eq_energies)

	# for i in special_sequences
	# 	pc1, pc2 = collect(eachrow(predict(pca_model, X[:, i])))
	# 	scatter!(pc1, pc2, markersize=10)
	# end
	plot!(
		xlabel="PC1",
		ylabel="PC2",
		title="Sequence level PCA"
	)
end

# ╔═╡ 9c485d2a-309c-4f53-9f9d-fc168a0e4c56
md"""
# Utils
"""

# ╔═╡ 9f87e631-f75c-4ccd-93ef-64341d6ce1e0
function Ri_sequence(sequence, model, step_type)
	Q = PottsEvolver.transition_rates(sequence, model, step_type)
	return vec(sum(Q, dims=1))
end

# ╔═╡ 2cb57e92-c84d-4a28-b872-5f9bf1da76ce
eq_R_sequence_potts = map(eq_sample) do s 
	sum(Ri_sequence(s, potts, step_type)) / rate_scale_potts
end

# ╔═╡ 2cc53754-c301-4eee-a917-8b0b2adb868e
Ri_av_potts = let
	R = mean(s -> Ri_sequence(s, potts, step_type), eq_sample)
	R/rate_scale_potts
end

# ╔═╡ 8554518d-f23e-4ac3-a675-63f0f57ce3ee
mean(Ri_av_potts)

# ╔═╡ 51c5a963-0b31-4608-9828-c3deaa77e666
let p = plot()
	histogram!(
		Ri_av_potts, normalize=:pdf;
		bins=range(0, 2.5, length=25), label="", linewidth=0.5,
	)
	plot!(
		xlabel="<Ri> - Potts",
		title="Distribution of average site-specific  rates",
	)
end

# ╔═╡ 0ddbd403-f892-45f1-bcf1-8d64a957aec8
Ri_av_profile = let
	R = mean(s -> Ri_sequence(s, profile, step_type), eq_sample)
	R/rate_scale_profile
end

# ╔═╡ aa6e4168-1a72-49ce-b597-dd2fb1b5074f
let p = plot()
	scatter!(Ri_av_profile, Ri_av_potts, label="")
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - profile",
		ylabel="<Ri> - potts",
		title="Step type: $(step_type)"
	)
end

# ╔═╡ 0ac727e0-396a-4989-aff6-a94dcb4dc56a
mean(Ri_av_profile)

# ╔═╡ be3020d1-c25e-4972-b2d0-77b90c7539f1
Ri_context_profile = Ri_av_profile

# ╔═╡ e15a99cf-836d-43aa-b86f-7de6526bc8ff
compute_Ri_gibbs(π) = 1 - sum(x -> x^2, π)

# ╔═╡ 8d4ec4de-7251-48ae-b7b1-da6c5036a9a6
function compute_Ri_glauber(π)
	R = 0
	for a in 1:q, b in Iterators.filter(!=(a), 1:q)
		R += π[b]*π[a]/(π[a]+π[b])
	end
	return R
end

# ╔═╡ 485a7d15-248f-4b2e-97c4-8e8c44d964c9
function softmax_mat!(H)
	for (c, x) in enumerate(eachcol(H))
	    max_val = maximum(x)
	    exp_x = exp.(x .- max_val)
	    H[:, c] .= exp_x / sum(exp_x)
	end
	return H
end

# ╔═╡ 822ca238-f20b-450b-a861-9da7d053d150
π_profile = softmax_mat!(copy(profile.h));

# ╔═╡ 5478c201-6e8e-45f1-b260-89c6cc772a2e
function context_dependent_probability(sequence, potts)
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

# ╔═╡ 8e4fa031-4ab2-4915-a273-264ac6df31c1
function Ri_context(sequence, potts, step_type)	
	(; L) = size(potts)
	p = context_dependent_probability(sequence, potts)
	return if step_type == :gibbs
		map(i -> compute_Ri_gibbs(p[:, i]), 1:L)
	elseif step_type == :glauber
		map(i -> compute_Ri_glauber(p[:, i]), 1:L)
	else
		error("Only handles gibbs and glauber for now")
	end
end

# ╔═╡ 7ae46e2f-7049-480e-9117-9cbffaf21c08
Ri_context_potts = mapreduce(hcat, eq_sample) do sequence
	Ri_context(sequence, potts, step_type) / rate_scale_potts
end;

# ╔═╡ 8b721751-a34a-47c5-ae63-8fb652d60bdf
let p = plot()
	histogram!(
		vec(Ri_context_potts[:, 1]), normalize=:pdf;
		bins=range(0, 2.5, length=25), label="", linewidth=0.5,
	)
	plot!(
		xlabel="Ri(a) - Potts",
		title="Context site rates (arbitrary eq. sequence)",
	)
end

# ╔═╡ 6eab7386-3b2e-423d-8a52-13edb177639b
let p = plot()
	histogram!(
		vec(Ri_context_potts[:, :]), normalize=:pdf;
		bins=range(0, 2.5, length=25), label="", linewidth=0.5,
	)
	plot!(
		xlabel="Ri(a) - Potts",
		title="Context site rates (concatenated)",
	)
end

# ╔═╡ bd4c0abd-44e1-4683-8bfc-8a70cd8a20fc
let p = plot()
	scatter(Ri_av_profile, Ri_context_potts[:, 1])
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - profile",
		ylabel="Ri(a) - potts",
		title="Step type: $(step_type)"
	)
end

# ╔═╡ 5f81b8e4-7170-44e4-84df-7f212fad84a8
pca_potts = fit(PCA, Ri_context_potts; maxoutdim=8);

# ╔═╡ 1e5741dd-b6d9-47a2-81c3-deeaae7cb417
pc_mat_potts = projection(pca_potts);

# ╔═╡ 3c933db2-b9d2-4b33-a31a-f6d0705c2748
sectors = let
	S = map(eachcol(pc_mat_potts)) do pc
		s = findall(>(threshold), abs.(pc))
		sort(s, by=i->abs(pc[i]), rev=true)
	end
	ticked = []
	for (i, sec) in enumerate(S)
		filter!(x -> !in(x, ticked), sec)
		append!(ticked, sec)
	end
	S
end

# ╔═╡ 13a4db0b-17ae-4c73-a12f-8d8aec978bfd
sectors[3]

# ╔═╡ 5f9d2a35-a274-4acc-9f09-3330f529f7f7
sectors[2]

# ╔═╡ cdf6c675-fc0f-4d3a-b094-31694fdba818
sectors[1]

# ╔═╡ 85739103-b10d-4517-82f0-a1285a6b9426
let p = plot()
	pc = 1
	histogram(pc_mat_potts[:, pc], bins=range(-0.25, 0.25, length=50), label="")
	vline!([threshold], line=(:black, :dash), label="sector threshold")
	vline!([-threshold], line=(:black, :dash), label="")
	plot!(
		title="Contribution of sites to PC-$pc",
	)
end

# ╔═╡ d29ed3b9-ac1b-4324-a863-2d0eebc7f6a7
let p = plot()
	pc1, pc2, pc3, pc4 = eachrow(predict(pca_potts, Ri_context_potts))
	scatter!(pc1, pc2, zcolor=eq_energies, label="")

	pc1, pc2, pc3, pc4 = eachrow(predict(pca_potts, Ri_context_profile))
	scatter!(pc1, pc2, label="profile", marker=(10, :green, :^))

	# for i in special_sequences
	# 	pc1, pc2 = collect(eachrow(predict(pca_potts, Ri_context_potts[:, i])))
	# 	scatter!(pc1, pc2, markersize=10)
	# end
	plot!(
		xlabel="PC1",
		ylabel="PC2",
		title="Context-dependent rates PCA"
	)
end

# ╔═╡ 6fb223f8-b4ec-4ea7-b3e3-e05e7336be6c
let
	pc1, pc2, pc3, pc4 = eachrow(predict(pca_potts, Ri_context_potts))
	plts = map(enumerate([pc1, pc2, pc3, pc4])) do (i, pc)
		scatter(
			eq_energies, pc;
			title="PC-$i",
			xlabel="energy",
			ylabel="",
			label="",
		)
	end
	plot(plts..., layout=grid(1,4), size=(1200, 400), bottom_margin=5mm)
end

# ╔═╡ 72d15313-f34a-43d1-8f7c-f0642c7f3dd7
let p = plot()
	(s1, s2) = (1, 2)
	scatter(
		Ri_context_potts[:, s1], Ri_context_potts[:, s2]; 
		label="", marker=(4, stroke(0)), alpha=.75,
	)
	# for sec in 1:3
	# 	scatter!(
	# 		Ri_context_potts[sectors[sec], s1], Ri_context_potts[sectors[sec], s2]; 
	# 		label="sector $sec", marker=(5, stroke(0))
	# 	)
	# end
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="Ri(a) - a=$s1",
		ylabel="Ri(a) - a=$s2",
		title="Context rates for two different sequences",
	)
end

# ╔═╡ 7e286ba2-79fd-4509-b7ab-1b5be6ca9c26


# ╔═╡ Cell order:
# ╠═1a746c08-b01d-4297-a472-5ecc5115a818
# ╠═79259294-9a90-48f2-a4a5-74d0d002ca0c
# ╠═8ae598ca-4459-4ff6-b106-e9306dbd102c
# ╠═29168bf4-bc36-46d1-ba82-c48d98c0a544
# ╟─952f6304-edc6-406a-a2a0-2d4dba9c0a6e
# ╠═739ebb17-cb0f-485d-b4e6-d866d0d0ac86
# ╠═e0637c8a-a2f7-4702-8391-5fcc5180a5de
# ╠═841eb864-3d38-41aa-b72b-d142c72572e0
# ╠═fe516a5d-2baa-4438-bada-0686a1526bba
# ╠═b5e40f1f-8e45-4c9d-a482-6ef9c4039b5a
# ╠═5b383f7a-2282-4e45-ab1a-6f8271470a43
# ╠═822ca238-f20b-450b-a861-9da7d053d150
# ╠═d8657e94-eebf-484d-a64a-a5cf479727fc
# ╠═53c7932e-2741-4101-83da-a2c544abad6c
# ╠═2cb57e92-c84d-4a28-b872-5f9bf1da76ce
# ╟─1d1596b6-7a1e-432f-891d-4e56f87117e2
# ╟─61037b0f-a686-400b-83cb-ffbf108f9953
# ╠═2cc53754-c301-4eee-a917-8b0b2adb868e
# ╠═0ddbd403-f892-45f1-bcf1-8d64a957aec8
# ╟─34291103-230a-4342-94a5-f0126397025a
# ╠═aa6e4168-1a72-49ce-b597-dd2fb1b5074f
# ╠═8554518d-f23e-4ac3-a675-63f0f57ce3ee
# ╠═0ac727e0-396a-4989-aff6-a94dcb4dc56a
# ╟─fbd83142-6a05-410c-bdaf-3eed148cc8ae
# ╟─51c5a963-0b31-4608-9828-c3deaa77e666
# ╟─492f6485-bc41-4042-a11d-f92f9c16b676
# ╟─cdbb32ec-b570-4c9f-bcee-7f08b5369b99
# ╠═be3020d1-c25e-4972-b2d0-77b90c7539f1
# ╠═7ae46e2f-7049-480e-9117-9cbffaf21c08
# ╟─d57c6769-e160-4ec1-87a3-e40259f497b0
# ╟─8b721751-a34a-47c5-ae63-8fb652d60bdf
# ╟─6eab7386-3b2e-423d-8a52-13edb177639b
# ╟─3e641f43-091e-4269-b547-8e84003658b9
# ╠═bd4c0abd-44e1-4683-8bfc-8a70cd8a20fc
# ╟─b3661579-d5c2-4b8f-b615-54301c23d7d2
# ╠═57075b84-e6e7-42c2-b0a9-651dec06bc50
# ╠═5f81b8e4-7170-44e4-84df-7f212fad84a8
# ╠═d29ed3b9-ac1b-4324-a863-2d0eebc7f6a7
# ╠═6fb223f8-b4ec-4ea7-b3e3-e05e7336be6c
# ╟─5d1e47ce-107c-46d6-a68c-856bb5c62c75
# ╠═1e5741dd-b6d9-47a2-81c3-deeaae7cb417
# ╠═54045efa-1089-4c4c-abf1-8c934aaab9da
# ╠═3c933db2-b9d2-4b33-a31a-f6d0705c2748
# ╠═13a4db0b-17ae-4c73-a12f-8d8aec978bfd
# ╠═5f9d2a35-a274-4acc-9f09-3330f529f7f7
# ╠═cdf6c675-fc0f-4d3a-b094-31694fdba818
# ╠═85739103-b10d-4517-82f0-a1285a6b9426
# ╠═72d15313-f34a-43d1-8f7c-f0642c7f3dd7
# ╟─3a18eb4a-478d-4e2b-9a6d-b13fb281bcac
# ╠═f8730097-3cda-480a-9ece-f4f92c55563d
# ╠═9bb8f187-c282-4bfa-9586-c4a73e6c5753
# ╠═5d5a13ea-2c2b-441f-8f62-8d11e3da1ceb
# ╟─9c485d2a-309c-4f53-9f9d-fc168a0e4c56
# ╠═9f87e631-f75c-4ccd-93ef-64341d6ce1e0
# ╠═8e4fa031-4ab2-4915-a273-264ac6df31c1
# ╠═e15a99cf-836d-43aa-b86f-7de6526bc8ff
# ╠═8d4ec4de-7251-48ae-b7b1-da6c5036a9a6
# ╠═5478c201-6e8e-45f1-b260-89c6cc772a2e
# ╠═485a7d15-248f-4b2e-97c4-8e8c44d964c9
# ╠═7e286ba2-79fd-4509-b7ab-1b5be6ca9c26

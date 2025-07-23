### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ 030dd09c-6fae-4b7f-a2f3-9daaed0fc065
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ ca2529fd-e220-4156-af3c-26fcfe3d83a6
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

# ╔═╡ 90075b87-5312-4cf6-9d6f-c9dc5f014ea8
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 77967270-3c57-4c45-91f1-da414ab6cf1c
PlutoUI.TableOfContents()

# ╔═╡ 40f9aefc-9093-4795-9525-18ac4fce1534
md"# Setup"

# ╔═╡ 71aa3a30-cb99-4772-a534-4c61854cc6fa
Plots.default(; pubfig(18)...)

# ╔═╡ f6bfb0b7-8229-403a-8786-8dcacfb0e75a
mm = Plots.PlotMeasures.mm

# ╔═╡ 961b24d7-c42b-4e8e-a017-945e5c3f3920
ref_families = CP.ref_families;

# ╔═╡ 2930d111-e1b1-4977-b6be-f3b3d076dfc5
begin
	step_type = :gibbs
	aa_or_cod = "aa"
end

# ╔═╡ 9da9a0da-b560-4dd3-a11f-ff873687cf8e
begin
	fam = "PF00072"
	profile = CP.load_model(family=(fam, "profile"))
	R_profile = ref_families[fam]["profile"]["av_sub_rate_model"][aa_or_cod][string(step_type)]
	PottsEvolver.set_gauge!(profile) # otherwise it's using the 0-sum gauge of Potts

	potts = CP.load_model(family=(fam, "potts"))
	R_potts = ref_families[fam]["potts"]["av_sub_rate_model"][aa_or_cod][string(step_type)]
end

# ╔═╡ 23a97fb6-e269-4b11-9a50-177f1a10e790
(;L, q) = size(profile)

# ╔═╡ 3c90eb60-0c17-43d6-a3b7-531eba3c4fe2
random_s0 = aa_or_cod == "aa" ? AASequence(L) : CodonSequence(L);

# ╔═╡ 488dcaa4-4d2b-4027-93a2-ef9bb7f78a1a
eq_sample_potts = let
	params = SamplingParameters(;
		sampling_type=:discrete,
		step_type=:gibbs,
		Teq=1000,
		burnin=50_000,
		# substitution_rate=R_potts,
	)
	mcmc_sample(
		potts, 1000, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	).sequences
end

# ╔═╡ 79b3d0a1-5432-4824-81bf-12501ebd39aa
eq_sample_profile = let
	params = SamplingParameters(;
		sampling_type=:discrete,
		step_type=:gibbs,
		Teq=L,
		burnin=10*L,
		substitution_rate=R_profile,
	)
	mcmc_sample(
		profile, 1000, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	).sequences
end

# ╔═╡ 80172b01-5ff3-4716-830f-568b448e81b9
nat_sequences = let
	S = read_fasta(projectdir(CP.ref_families[fam]["alignment"]))
	S = [AASequence(s) for s in S]
	S = S[1:50:end]
end

# ╔═╡ 8c5cd9f2-2ad3-4384-ba3a-192b4976f701
md"""
# Results
"""

# ╔═╡ 7564c1aa-2a70-4b62-9e5b-7a00dc54bf35
md"""
## Sequence substitution rate
"""

# ╔═╡ 3a6155d1-c9c0-4549-a969-4311c8331e92
md"""
Total sequence substitution rate evaluated for the profile and Potts models, for an ensemble of Potts sequences.
The $x$ and $y$-axes of the plot have the same limits to highlight the difference in distribution.
"""

# ╔═╡ fe23c8ef-f563-44cf-aa13-02cba0c60e41
md"""
Distribution of sequence substitution rates for profile and potts, based on a sample of each model. 

*Note*: I could also use a shared sample from the Potts model. However, it seems to generate a tiny fraction of sequences that are unfrequent in the profile, maybe because it's not completely equilibrated? 
"""

# ╔═╡ ab7d7678-9e51-4c82-ad9a-77105c4f02a7
md"""
## Average site-specific substitution rate
"""

# ╔═╡ b8949a81-3e7b-4f18-bfc0-0f4573b3637a
Ri_av_potts = mean(eq_sample_potts) do s
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	vec(sum(Q, dims=1)) /  R_potts*L
end

# ╔═╡ b4f2018a-149b-4157-a4e9-3a279358cade
Ri_av_profile = mean(eq_sample_potts) do s
	Q = PottsEvolver.transition_rates(s, profile, step_type)
	vec(sum(Q, dims=1))/R_profile*L
end

# ╔═╡ 6fc8f022-010c-4fa9-98f4-b015638d8e0f
let p = plot()
	scatter!(Ri_av_potts, Ri_av_profile, label="")
	plot!([1e-3, 1.5], [1e-3, 1.5], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - Potts",
		ylabel="<Ri> - Profile",
		title="Av. site-specific sub. rate - $(step_type)",
	)
end

# ╔═╡ 9cbf663e-30e6-4aa0-bb99-2db495b9336c
md"""
## Site-specific rates in particular sequences
"""

# ╔═╡ 7fd9a159-367a-4970-874c-d6361493f78a
representative_seqs = let
	E = map(s -> energy(s, potts), eq_sample_potts)
	idx = sortperm(E)
	di = div(length(E)-1, 8) # for 9 sequences
	idx = idx[1:di:end]
	eq_sample_potts[idx]
  end

# ╔═╡ 048869d6-9919-4984-aa59-397a8d02ccde
Ri_seqs_potts = map(representative_seqs) do s
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	vec(sum(Q, dims=1))/R_profile*L
end

# ╔═╡ 9d41c186-04f3-4c30-a46e-a89322c2b56c
Ri_seqs_profile = map(representative_seqs) do s
	Q = PottsEvolver.transition_rates(s, profile, step_type)
	vec(sum(Q, dims=1))/R_profile*L
end

# ╔═╡ 776b2185-5ff0-47b1-a7cc-3b9047529b25
let 
	plts = map(enumerate(representative_seqs)) do (i, s)
		E = round(energy(s, potts); sigdigits=3)
		p = scatter(Ri_seqs_potts[i], Ri_seqs_profile[i], label="")
		plot!([0, 1.5], [0, 1.5], label="", line=(:black, :dash))
		plot!(
			title="E = $E", 
			xlabel="Ri(s) - potts",
			ylabel="Ri(s) - profile",
		)
	end
	plot(
		plts...; layout=grid(3,3), size=(1500,1500), plot_title=step_type,
	)
end

# ╔═╡ df47abe2-f36c-4097-a4db-a1dc00ba4a66


# ╔═╡ c2f3a751-606e-4479-9624-7c1cc8ca62ad
md"""
For Gibbs, there is no Gamma distribution. 

For Glauber, Gamma is good for both profile and Potts, but
- seems to fit Potts better
- the width of the Gamma is larger for Potts ($\alpha \sim 0.6$ vs $\alpha\sim 1$)
"""

# ╔═╡ e3b4c9a2-9087-4259-add3-77e18d93edd7
md"""
# Checks
"""

# ╔═╡ 6b0cdb37-ca28-4881-9e93-7871c5d60e78
let p = plot()
	f1_prof = vec(site_specific_frequencies(Alignment(eq_sample_profile)))
	f1_potts = vec(site_specific_frequencies(Alignment(eq_sample_potts)))

	scatter(f1_potts, f1_prof, label="")
	plot!([1e-4,1], [1e-4,1])
	plot!(
		scale=:log10,
		lim=(5e-4, 5e-4),
		xlabel="potts",
		ylabel="profile",
	)
end

# ╔═╡ 49ca5249-0b4b-42e2-9efe-53544d58bc4f
let p = plot()
	profE_prof = map(s -> energy(s, profile), eq_sample_profile)
	profE_potts = map(s -> energy(s, profile), eq_sample_potts)

	pottsE_prof = map(s -> energy(s, potts), eq_sample_profile)
	pottsE_potts = map(s -> energy(s, potts), eq_sample_potts)

	profE_nat = map(s -> energy(s, profile), nat_sequences)
	pottsE_nat = map(s -> energy(s, potts), nat_sequences)
	
	density!(profE_potts, label="Eprof - potts sample", linestyle=:dashdot)
	density!(profE_prof, label="Eprof - profile sample", linestyle=:dashdot)
	density!(profE_nat, label="Eprof - nat", linestyle=:dashdot, color=:black)

	density!(pottsE_potts, label="Epotts - potts sample", color=1)
	density!(pottsE_prof, label="Epotts - profile sample", color=2)
	density!(pottsE_nat, label="Epotts - nat",  color=:black)
end

# ╔═╡ f3a3443e-8728-4e80-9247-4e6ac5fb3ee9
let
	profE_potts = map(s -> energy(s, profile), eq_sample_potts)
	pottsE_potts = map(s -> energy(s, potts), eq_sample_potts)
	scatter(profE_potts, pottsE_potts, label="")
	plot!(
		xlabel="E - potts",
		ylabel="E - profile",
		title="Sequences: sample of potts"
	)
end

# ╔═╡ c44fb09b-7096-4353-a005-4384184191ff
md"""
# Utils
"""

# ╔═╡ 626455c9-1ca7-44ba-9f16-29cfc39df21a
function R(sequence::AbstractSequence, model, step_type)
	return sum(PottsEvolver.transition_rates(sequence, model, step_type))
end

# ╔═╡ 2d63451d-1f97-46bf-a179-5f7d309eba37
let p = plot()
	R_seq_potts = map(s -> R(s, potts, step_type), eq_sample_potts)/R_potts*L
	R_seq_profile = map(s -> R(s, profile, step_type), eq_sample_potts)/R_profile*L
	
	scatter!(R_seq_potts, R_seq_profile, label="")
	plot!(
		xlabel="R - potts",
		ylabel="R - profile",
		lim=extrema(R_seq_potts),
		title="Sequence sub. rate - $(step_type)",
	)
end

# ╔═╡ 51503a4e-fd60-4e4d-811c-95b446d68947
let p = plot()
	R_seq_potts = map(s -> R(s, potts, step_type), eq_sample_potts)/R_potts*L
	R_seq_profile = map(s -> R(s, profile, step_type), eq_sample_potts)/R_profile*L
	
	density!(R_seq_potts, label="Potts")
	density!(R_seq_profile, label="Profile")

	vline!([mean(R_seq_potts)], color=1, line=(:dash), label="")
	vline!([mean(R_seq_profile)], color=2, line=(:dash), label="")

	plot!(
		xlabel="R (sequence)",
		title="Distribution of sequence sub. rate - $(step_type)"
	)
end

# ╔═╡ 5ea466b9-2558-4d8d-8bbb-26f383225230
function normalize!(x)
	x .= x/sum(x)
	return x
end

# ╔═╡ a056ae12-ae5c-4d6f-883c-0615bcd0973e
π = let
	π = zeros(Float64, q, L)
	for i in 1:L
		π[:, i] .= normalize!(exp.(profile.h[:, i]))
	end
	π
end

# ╔═╡ b5bdd52d-7808-46e8-8e39-c561c1c3e014
function gamma_plot(R)
	p = plot()
	# Gamma fit
	# we expect a/b = 1
	G = fit(Gamma, R)
	(α, θ) = params(G)
	a, b = round(α, sigdigits=3), round(1/θ, sigdigits=3)

	# Plot
	rvals = range(0, 4, length=100)
	histogram!(
		p, R, normalize=:pdf;
		bins=range(0, 4, length=25), label="", linewidth=0.5,
	)
	plot!(
		p, rvals, [pdf(G, r) for r in rvals];
		line=(:black, 2), label="Γ(a=$a, b=$b)",
	)
	return p
end

# ╔═╡ a2046de1-069c-4de0-a133-fdf6f66d6834
p_gamma_potts = let p = plot()
	R = vcat(Ri_seqs_potts...)
	p = gamma_plot(R)

	plot!(
		xlabel="Ri",
		ylabel="",
		title="Potts"
	)
end;

# ╔═╡ 067ec86d-62ba-4f62-9c2a-3f3051a95fae
p_gamma_profile = let p = plot()
	R = vcat(Ri_seqs_profile...)
	p = gamma_plot(R)

	plot!(
		xlabel="Ri",
		ylabel="",
		title="Profile"
	)
end;

# ╔═╡ dbff1dd8-3acd-4cce-bb48-2bc6890721be
plot(
	p_gamma_profile, p_gamma_potts;
	layout=grid(1, 2), 
	size=(1200, 600),
	bottom_margin=7mm,
	plot_title="Concat. site-specific sub. rate - $(step_type)",
)

# ╔═╡ Cell order:
# ╠═030dd09c-6fae-4b7f-a2f3-9daaed0fc065
# ╠═ca2529fd-e220-4156-af3c-26fcfe3d83a6
# ╠═77967270-3c57-4c45-91f1-da414ab6cf1c
# ╟─40f9aefc-9093-4795-9525-18ac4fce1534
# ╠═90075b87-5312-4cf6-9d6f-c9dc5f014ea8
# ╠═71aa3a30-cb99-4772-a534-4c61854cc6fa
# ╠═f6bfb0b7-8229-403a-8786-8dcacfb0e75a
# ╠═961b24d7-c42b-4e8e-a017-945e5c3f3920
# ╠═2930d111-e1b1-4977-b6be-f3b3d076dfc5
# ╠═9da9a0da-b560-4dd3-a11f-ff873687cf8e
# ╠═23a97fb6-e269-4b11-9a50-177f1a10e790
# ╠═3c90eb60-0c17-43d6-a3b7-531eba3c4fe2
# ╠═488dcaa4-4d2b-4027-93a2-ef9bb7f78a1a
# ╠═79b3d0a1-5432-4824-81bf-12501ebd39aa
# ╠═80172b01-5ff3-4716-830f-568b448e81b9
# ╟─8c5cd9f2-2ad3-4384-ba3a-192b4976f701
# ╟─7564c1aa-2a70-4b62-9e5b-7a00dc54bf35
# ╟─3a6155d1-c9c0-4549-a969-4311c8331e92
# ╟─2d63451d-1f97-46bf-a179-5f7d309eba37
# ╟─fe23c8ef-f563-44cf-aa13-02cba0c60e41
# ╠═51503a4e-fd60-4e4d-811c-95b446d68947
# ╟─ab7d7678-9e51-4c82-ad9a-77105c4f02a7
# ╠═b8949a81-3e7b-4f18-bfc0-0f4573b3637a
# ╠═b4f2018a-149b-4157-a4e9-3a279358cade
# ╟─6fc8f022-010c-4fa9-98f4-b015638d8e0f
# ╟─9cbf663e-30e6-4aa0-bb99-2db495b9336c
# ╠═7fd9a159-367a-4970-874c-d6361493f78a
# ╠═048869d6-9919-4984-aa59-397a8d02ccde
# ╠═9d41c186-04f3-4c30-a46e-a89322c2b56c
# ╠═776b2185-5ff0-47b1-a7cc-3b9047529b25
# ╠═df47abe2-f36c-4097-a4db-a1dc00ba4a66
# ╠═a2046de1-069c-4de0-a133-fdf6f66d6834
# ╠═067ec86d-62ba-4f62-9c2a-3f3051a95fae
# ╟─c2f3a751-606e-4479-9624-7c1cc8ca62ad
# ╠═dbff1dd8-3acd-4cce-bb48-2bc6890721be
# ╟─e3b4c9a2-9087-4259-add3-77e18d93edd7
# ╠═6b0cdb37-ca28-4881-9e93-7871c5d60e78
# ╠═49ca5249-0b4b-42e2-9efe-53544d58bc4f
# ╠═f3a3443e-8728-4e80-9247-4e6ac5fb3ee9
# ╟─c44fb09b-7096-4353-a005-4384184191ff
# ╠═a056ae12-ae5c-4d6f-883c-0615bcd0973e
# ╠═626455c9-1ca7-44ba-9f16-29cfc39df21a
# ╠═5ea466b9-2558-4d8d-8bbb-26f383225230
# ╠═b5bdd52d-7808-46e8-8e39-c561c1c3e014

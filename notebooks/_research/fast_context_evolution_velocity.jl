### A Pluto.jl notebook ###
# v0.20.16

using Markdown
using InteractiveUtils

# ╔═╡ d2b86653-a539-485a-ba18-c1714ad279e9
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 3def24c2-ec29-423c-b95b-b77b63447ae2
begin
	using BioSequenceMappings
	using Chain
	using DataFrames
	using DataFramesMeta
	using Distributions
	using LaTeXStrings
	using Logging, LoggingExtras
	using MultivariateStats
	using PottsEvolver
	using ContinuousPotts
	using PlutoUI
	using StatsBase
	using StatsPlots
end

# ╔═╡ ffe1064a-e4a3-4bda-aaef-485c288583bf
TableOfContents()

# ╔═╡ d5ed259d-a98f-4c48-a1c0-23c5b25e1cfe
family = "PF00072"

# ╔═╡ 2c4cfebc-a209-442a-ac79-8f2fbc4f3780
step_type = :glauber

# ╔═╡ 0dcaa2ec-349c-4d3f-9361-08f7ced2d770
chunk_labels = (
	"context-dependent",
	"intermediate",
	"context-independent",
)

# ╔═╡ 6842d1ce-b8e1-4914-ac71-d870f217257a
md"""
## Average rates: Potts vs profile
Checking that average rates are roughly the same in Potts and profile models
"""

# ╔═╡ 995b3bd4-dc7e-4100-99f6-13244fa86d23
md"""
## Rates in fast (and slow) context
"""

# ╔═╡ a4cc7093-6c84-47a3-9128-ce7d968521a3
md"""
The plots below confirms that in the fast context, the context-dependent sites evolve faster than they do on average. On the other hand the context independent sites are spread around the diagonal.  
"""

# ╔═╡ 99aa46af-216f-4da7-aa22-4df027950eeb
md"""
The plot below shows that in the fast context, context-dependent sites have a higher rate in the potts than in the profile. This is barely surprising given *(i)* the plots above, *(ii)* the fact that $\langle R_i \rangle$ are similar in the potts and profile and *(iii)* that for the profile $\langle R_i \rangle$ is identical to the context rate. 
"""

# ╔═╡ 28f46502-e044-4562-a817-dca5494b5d86
md"""
## Average rates of chunks, in different contexts and vs profile 
"""

# ╔═╡ eeb2294e-3378-4c07-b708-a056a53ab8d1
md"""
What this shows.
- the context dependents sites evolve on average faster in the fast and slower in the slow context 
- compared to their average profile evolutionary rate (which happens to be a bit higher  than the Potts), they evolve faster in the fast, and slower in the slow context. 
- this is also true for the two other categories of sites, although the effect is much smaller. 

This implies that if I start a simulation from the fast context and look at the context dependent sites, I should see **more** mutations in the Potts than in the profile. 
One caveat is that I am looking at the context rate, and not the rate in the sequence. The context rate is never actually used in the simulation, it is a bit of an artificial quantity. 
"""

# ╔═╡ 96ae9360-0757-467e-94b1-a213e2c1f472
md"""
# Tmp
"""

# ╔═╡ 0ae27c89-5254-404c-8d6b-9909bd2866b1
md"""
# Chains starting from the fast context
"""

# ╔═╡ 3d70475b-da6c-4f42-b187-e4a51d738fc7
md"""
## Setup 
"""

# ╔═╡ f9ba3e74-8aef-496f-9508-94167261d215
function count_substitutions_at_sites(substitutions, sites)
	sites = Set(sites)
	return map(substitutions) do subs
		mutations = subs.substitutions
		count(mutations) do mut
			mut[1].pos in sites
		end
	end
end

# ╔═╡ 08f289c8-ae1d-4bcd-a258-ebada095719c
function count_substitutions(substitutions)
	return map(s -> s.number_substitutions, substitutions)
end

# ╔═╡ 9c11ad23-bb4b-46c4-8692-854e9e8370c4


# ╔═╡ ba903df6-a43a-4224-8b49-954f8004a182
md"""
## Sampling chains
"""

# ╔═╡ 211151a0-f160-4a96-8d5a-5069ca1037cc
Nreps = 1000

# ╔═╡ 06288727-b5a3-49d7-b9bb-ee621b686b44
dt = 0.01

# ╔═╡ 73d8e907-eaad-4708-a609-54ff4ec18661
tvals_chains = 0:dt:.5

# ╔═╡ 8cc873eb-9474-472f-97db-9032d9ae71c4
md"""
## Number of substitutions vs time 
"""

# ╔═╡ 51742f7b-529c-40de-ad5d-36372d6c6b3c
md"""
## Mean rate of sequences vs time
"""

# ╔═╡ d4495ad5-65d4-4c85-ad90-0fb2708d44ff
md"""
## Hamming distance vs time
"""

# ╔═╡ cc6f5613-2262-40da-bf42-e448148209de
md"# Functions"

# ╔═╡ 15c01aec-d02e-4bf0-98b4-9c9fd790eb88
"""
	load_sequence_and_models(family; M_max=1000)
"""
function load_sequence_and_models(family; M_max=1000)
	potts = CP.load_model(family=(family, "potts"))
	profile = CP.load_model(family=(family, "profile"))

	fastafile = projectdir(CP.ref_families[family]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	if size(aln, 2) > M_max 
		aln = BioSequenceMappings.subsample_random(aln, M_max)
	end
	# natural as vector of AASequence
	natural = map(AASequence, aln)

	return potts, profile, natural
end

# ╔═╡ 25a1ea28-a086-433e-a92a-d7c6edfb9725
potts, profile, natural = load_sequence_and_models(family)

# ╔═╡ c640264b-e575-429b-afeb-b64da41c902f
R_nat = map(natural) do seq
	CP.unscaled_total_substitution_rate(seq, potts, step_type)
end

# ╔═╡ 66b97d12-f418-4b88-bcd7-4625cfba875b
R_nat_perm = sortperm(R_nat, rev=true)

# ╔═╡ 70ca32f1-a9de-4171-acfd-5627bff2ca8c
mean(R_nat)

# ╔═╡ 76446798-6a97-4c17-ba42-baa972d34f08
(;L, q) = size(potts)

# ╔═╡ 635aca29-121d-4da8-9378-0589d3ab14ae
slow_context = natural[R_nat_perm[950]]

# ╔═╡ 5ce613db-d0c1-4820-a83c-8dd00c27b1f2
fast_context = natural[R_nat_perm[50]]

# ╔═╡ df28a9d9-4e54-45a9-87f5-3d68a00b3f7d
Ri_av, Ω = let 
	R = mean(natural) do sequence # LxM matrix
		CP.Ri_context(sequence, potts, step_type)
	end
	Ω = mean(R)
	R / Ω, Ω
end

# ╔═╡ 95825bb2-7052-4621-8204-0b68f80f70a8
sampling_parameters = SamplingParameters(;
	sampling_type=:continuous,
	step_type,
	Teq=0.,
	burnin=0,
	substitution_rate=L*Ω,
	track_substitutions=true,
)

# ╔═╡ 7dc2e0e4-88be-475d-a9a6-10cdedcab2d9
Ri_av_prof, Ω_prof = let 
	R = mean(natural) do sequence # LxM matrix
		CP.Ri_context(sequence, profile, step_type)
	end
	Ω = mean(R)
	R / Ω, Ω
end

# ╔═╡ f07cb41b-3c74-477e-9726-69614677f2af
sampling_parameters_profile = SamplingParameters(;
	sampling_type=:continuous,
	step_type,
	Teq=0.,
	burnin=0,
	substitution_rate=L*Ω_prof,
	track_substitutions=true,
)

# ╔═╡ d9be4c36-4d95-4f3a-ac47-a372b0d21111
Ri_fast_context_profile = CP.Ri_context(fast_context, profile, step_type) / Ω_prof

# ╔═╡ e44247f8-f982-4e3a-98b1-412b556e2a2c
Ri_fast_context = CP.Ri_context(fast_context, potts, step_type) / Ω

# ╔═╡ 1c0b4ef4-45b6-412a-87ad-a8b46e452523
Ri_slow_context = CP.Ri_context(slow_context, potts, step_type) / Ω

# ╔═╡ 4ba814ef-be38-42f6-acbb-5571b4600539
R_fast_potts = let 
	Q = PottsEvolver.transition_rates(fast_context, potts, step_type)
	sum(Q) / Ω / L
end

# ╔═╡ ece5bde3-58b9-46bf-bc69-b374435b2083
R_fast_profile = let 
	Q = PottsEvolver.transition_rates(fast_context, profile, step_type)
	sum(Q) / Ω_prof / L
end

# ╔═╡ 88e89de4-57c4-42ac-9875-e127ae7f011f
chains_potts = map(1:Nreps) do _
	mcmc_sample(
		potts, tvals_chains, fast_context, sampling_parameters;
		alignment_output=false, 
	)
end;

# ╔═╡ 53ff3472-7c9c-4213-8a16-594342dfa203
all_substitutions_potts = mean(chains_potts) do chain
	count_substitutions(chain.info)
end

# ╔═╡ f5637d42-dfbf-405c-85c1-c74adb716f71
hamming_init_potts = mean(chains_potts) do chain
	map(s -> hamming(fast_context, s), chain.sequences)
end

# ╔═╡ 7abf8a38-1726-45e5-8926-b5e8aab401b4
chains_profile = map(1:Nreps) do _
	mcmc_sample(
		profile, tvals_chains, fast_context, sampling_parameters_profile;
		alignment_output=false, 
	)
end;

# ╔═╡ a3a011c7-3ec4-42d6-96ad-78e9093e29e3
all_substitutions_profile = mean(chains_profile) do chain
	count_substitutions(chain.info)
end

# ╔═╡ d417014d-e43d-43b4-be6d-744d640b4597
let p = plot()
	plot!(tvals_chains[2:end], all_substitutions_potts, label="Potts")
	plot!(tvals_chains[2:end], all_substitutions_profile, label="Profile")

	hline!([R_fast_potts * L *dt], color=1, label="Potts - expected", line=(:dash))
	hline!(
		[R_fast_profile * L *dt]; 
		color=2, label="Profile - expected", line=(:dash)
	)

	plot!(
		xlabel="time",
		ylabel="Num subs",
		title="Number of substitutions per time interval\n All sequence",
	)
end

# ╔═╡ dbbc23e9-6470-4e30-aa65-75b2286d30a5
hamming_init_profile = mean(chains_profile) do chain
	map(s -> hamming(fast_context, s), chain.sequences)
end

# ╔═╡ 16d860b0-fb02-4abc-a6ba-3a109be69945
let p = plot()
	plot!(tvals_chains, hamming_init_potts, label="Potts")
	plot!(tvals_chains, hamming_init_profile, label="Profile")
end

# ╔═╡ 85a965ac-4527-4cd2-986a-96636e2c3ff6
R_potts_v_t = mean(chains_potts[1:50]) do chain
	map(chain.sequences) do seq
		CP.unscaled_total_substitution_rate(seq, potts, step_type) / Ω / L
	end
end

# ╔═╡ c6d4ec3f-4dbf-49f0-80bb-0e0fed2c1a77
R_profile_v_t = mean(chains_profile[1:50]) do chain
	map(chain.sequences) do seq
		CP.unscaled_total_substitution_rate(seq, profile, step_type) / Ω_prof / L
	end
end

# ╔═╡ cfe0882c-7c9e-4e9f-a6ad-09a9ee01a246
let p = plot()
	plot!(tvals_chains, R_potts_v_t, label="Potts")
	plot!(tvals_chains, R_profile_v_t, label="Profile")
	hline!([1.], label="", line=(:black, :dash))
	plot!(
		xlabel="time",
		ylabel="<R>",
		title="Average rate, starting from fast context"
	)
end

# ╔═╡ 3bd075ea-0ca1-4468-89b8-c0fe635a3175


# ╔═╡ 6251c6c1-b7b0-425f-af31-d14514165c81
"""
	get_contexts(family, step_type; qs=[.1, .5, .9])

Return an array of tuple (init, R). 
"""
function get_contexts(family, step_type)
	dat_init = wload(datadir("initial_sequences", family, "initial_sequences.jld2"))
	initial_sequences = collect(values(dat_init[string(step_type)]))
	return sort(initial_sequences, by=x->x[2])
end

# ╔═╡ 74172219-99dc-4509-aca6-e3533bafe4bb
function get_R_context_matrix(sequences, potts, step_type)
	R_mat = mapreduce(hcat, sequences) do sequence
		CP.Ri_context(sequence, potts, step_type)
	end
	# normalize and return - average rate should be one
	Ω = mean(R_mat)
	return R_mat / Ω, Ω
end

# ╔═╡ b1b7ac63-4f38-4415-9fed-e46fa793c66c
"""
	get_site_ranking(Rmat)
"""
function get_site_ranking(Rmat)
	# Rmat is of dimensions LxM
	Rmat = Rmat .- mean(Rmat, dims=2) # remove mean over seqs
	C = Rmat * Rmat' / size(Rmat, 2) # LxL matrix
	site_ranking, score, _ = CP.variance_contribution_scores(C)
	return site_ranking, score
end

# ╔═╡ 827852e3-9c24-4b66-98c3-659246a39d3a
function get_chunks(natural, potts, step_type)
	R_mat, Ω = get_R_context_matrix(natural, potts, step_type)
	site_ranking, _ = get_site_ranking(R_mat)
	return site_ranking
end

# ╔═╡ ab163f88-002a-4a00-8d87-c9e680e3bdad
chunks = let 
	site_ranking = get_chunks(natural, potts, step_type)
	K = Int(round(L/3))
	(site_ranking[1:K], site_ranking[(K+1):2*K], site_ranking[(2*K+1):end])
end

# ╔═╡ 8902c4e0-9950-47d8-b688-79dfded4c9b9
let p = plot()
	for (c, label) in zip(1:3, chunk_labels)
		scatter!(Ri_av_prof[chunks[c]], Ri_av[chunks[c]]; label)
	end
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - profile",
		ylabel="<Ri> - potts",
	)
end

# ╔═╡ b015c20b-4a37-4dff-8343-d319aa56dd19
let
	scatter(
		Ri_av, Ri_fast_context, label=""
	)
	scatter!(
		Ri_av[chunks[1]], Ri_fast_context[chunks[1]], label="context-dependent"
	)
	scatter!(
		Ri_av[chunks[end]], Ri_fast_context[chunks[end]], label="context-independent"
	)
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - Potts",
		ylabel="Ri - context",
		title="Fast context"
	)
end

# ╔═╡ 4776c208-fd35-4576-867f-358054ebd17d
let
	scatter(
		Ri_av, Ri_slow_context, label=""
	)
	scatter!(
		Ri_av[chunks[1]], Ri_slow_context[chunks[1]], label="context-dependent"
	)
	scatter!(
		Ri_av[chunks[end]], Ri_slow_context[chunks[end]], label="context-independent"
	)
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - Potts",
		ylabel="Ri - context",
		title="Slow context"
	)
end

# ╔═╡ 48850e2a-70ec-4cf7-8c99-b1ecb1f8b381
let
	scatter(
		Ri_av_prof, Ri_fast_context, label=""
	)
	scatter!(
		Ri_av_prof[chunks[1]], Ri_fast_context[chunks[1]], label="context-dependent"
	)
	scatter!(
		Ri_av_prof[chunks[end]], Ri_fast_context[chunks[end]], label="context-independent"
	)
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - profile",
		ylabel="Ri - context",
		title="Fast context"
	)
end

# ╔═╡ dd88f5d7-5d4b-43d1-b2f0-691c6b94a205
let
	scatter(
		Ri_av_prof, Ri_slow_context, label=""
	)
	scatter!(
		Ri_av_prof[chunks[1]], Ri_fast_context[chunks[1]], label="context-dependent"
	)
	scatter!(
		Ri_av_prof[chunks[end]], Ri_fast_context[chunks[end]], label="context-independent"
	)
	plot!([0, 2], [0, 2], line=(:black, :dash), label="")
	plot!(
		xlabel="<Ri> - profile",
		ylabel="Ri - context",
		title="Fast context"
	)
end

# ╔═╡ c064108a-7d4f-4246-8a16-378b40035478
let p = plot()
	for (context, label) in zip(1:3, ["slow", "intermediate", "fast"])
		Ri_context = CP.Ri_context(init_sequences[context][1], potts, step_type) / Ω
		# average Ri in this context for each chunk
		Ri_context_chunkav = map(1:3) do c
			mean(Ri_context[chunks[c]])
		end
		scatter!(Ri_context_chunkav; label)
	end

	Ri_av_bychunk = map(1:3) do c 
		mean(Ri_av[chunks[c]])
	end
	scatter!(Ri_av_bychunk; label="Average over nats")

	Ri_av_bychunk = map(1:3) do c 
		mean(Ri_av_prof[chunks[c]])
	end
	scatter!(Ri_av_bychunk; label="Average over nats - profile")
		
	plot!(
		xticks=([1, 2, 3], chunk_labels),
		xlim=(0.5, 3.5),
	)
end

# ╔═╡ 687296f6-8854-4042-94d4-4426a7d920c0
let p = plot()
	function compute_Ri(sequence, model, step_type)
		Q = PottsEvolver.transition_rates(sequence, model, step_type)
		return sum(Q, dims=1)/Ω
	end
	
	for (context, label) in zip(1:3, ["slow", "intermediate", "fast"])
		Ri_context_naive = compute_Ri(init_sequences[context][1], potts, step_type)
		# average Ri in this context for each chunk
		Ri_context_chunkav = map(1:3) do c
			mean(Ri_context_naive[chunks[c]])
		end
		scatter!(Ri_context_chunkav; label)
	end

	Ri_av_bychunk = map(1:3) do c 
		mean(Ri_av[chunks[c]])
	end
	scatter!(Ri_av_bychunk; label="Average over nats")

	Ri_av_bychunk = map(1:3) do c 
		mean(Ri_av_prof[chunks[c]])
	end
	scatter!(Ri_av_bychunk; label="Average over nats - profile")
		
	plot!(
		xticks=([1, 2, 3], chunk_labels),
		xlim=(0.5, 3.5),
		title="Same as above, but dependent on state at sites"
	)
end

# ╔═╡ d7b9d53b-02dc-4125-9792-d1ec12fe7feb
map(c -> mean(Ri_av_prof[c]), chunks)

# ╔═╡ 28327b64-5780-472d-a223-bdb37543e04d
map(c -> mean(Ri_av[c]), chunks)

# ╔═╡ 3b04bab3-f9a4-4a62-84f2-2d620813b398
map(c -> mean(Ri_fast_context[c]), chunks)

# ╔═╡ eacadda4-39c2-4e02-8a88-3cb9946e807c
chunks

# ╔═╡ 0e8ec2e3-b061-4c47-a1ab-530d161e0b4e
chunkone_substitutions_potts = mean(chains_potts) do chain
	count_substitutions_at_sites(chain.info, chunks[1])
end

# ╔═╡ 965df445-fe86-4c84-9465-685a7e28d4a0
chunkone_substitutions_profile = mean(chains_profile) do chain
	count_substitutions_at_sites(chain.info, chunks[1])
end

# ╔═╡ 133a7a56-24a9-4235-bece-46c95d77abc4
let p = plot()
	plot!(tvals_chains[2:end], chunkone_substitutions_potts, label="Potts")
	plot!(tvals_chains[2:end], chunkone_substitutions_profile, label="Profile")

	plot!(
		xlabel="time",
		ylabel="Num subs",
		title="Number of substitutions per time interval\n Context dependent sites",
	)
end

# ╔═╡ e8a3589d-5ab5-49c8-837a-902ef2613c4b
hamming_init_chunkone_potts = mean(chains_potts) do chain
	map(s -> hamming(fast_context, s; positions=chunks[1]), chain.sequences)
end

# ╔═╡ b44591de-e5a7-45d6-b899-935e2cf2e7ae
hamming_init_chunkone_profile = mean(chains_profile) do chain
	map(s -> hamming(fast_context, s; positions=chunks[1]), chain.sequences)
end

# ╔═╡ bced2733-bb4d-4ca1-b95f-b4b7154811e7
let p = plot()
	plot!(tvals_chains, hamming_init_chunkone_potts, label="Potts")
	plot!(tvals_chains, hamming_init_chunkone_profile, label="Profile")
end

# ╔═╡ Cell order:
# ╠═d2b86653-a539-485a-ba18-c1714ad279e9
# ╠═3def24c2-ec29-423c-b95b-b77b63447ae2
# ╠═ffe1064a-e4a3-4bda-aaef-485c288583bf
# ╠═d5ed259d-a98f-4c48-a1c0-23c5b25e1cfe
# ╠═2c4cfebc-a209-442a-ac79-8f2fbc4f3780
# ╠═25a1ea28-a086-433e-a92a-d7c6edfb9725
# ╠═c640264b-e575-429b-afeb-b64da41c902f
# ╠═66b97d12-f418-4b88-bcd7-4625cfba875b
# ╠═76446798-6a97-4c17-ba42-baa972d34f08
# ╠═635aca29-121d-4da8-9378-0589d3ab14ae
# ╠═5ce613db-d0c1-4820-a83c-8dd00c27b1f2
# ╠═70ca32f1-a9de-4171-acfd-5627bff2ca8c
# ╠═ab163f88-002a-4a00-8d87-c9e680e3bdad
# ╠═0dcaa2ec-349c-4d3f-9361-08f7ced2d770
# ╟─6842d1ce-b8e1-4914-ac71-d870f217257a
# ╠═df28a9d9-4e54-45a9-87f5-3d68a00b3f7d
# ╠═7dc2e0e4-88be-475d-a9a6-10cdedcab2d9
# ╠═8902c4e0-9950-47d8-b688-79dfded4c9b9
# ╟─995b3bd4-dc7e-4100-99f6-13244fa86d23
# ╠═d9be4c36-4d95-4f3a-ac47-a372b0d21111
# ╠═e44247f8-f982-4e3a-98b1-412b556e2a2c
# ╠═1c0b4ef4-45b6-412a-87ad-a8b46e452523
# ╟─a4cc7093-6c84-47a3-9128-ce7d968521a3
# ╟─b015c20b-4a37-4dff-8343-d319aa56dd19
# ╟─4776c208-fd35-4576-867f-358054ebd17d
# ╟─99aa46af-216f-4da7-aa22-4df027950eeb
# ╠═48850e2a-70ec-4cf7-8c99-b1ecb1f8b381
# ╠═dd88f5d7-5d4b-43d1-b2f0-691c6b94a205
# ╟─28f46502-e044-4562-a817-dca5494b5d86
# ╟─eeb2294e-3378-4c07-b708-a056a53ab8d1
# ╠═c064108a-7d4f-4246-8a16-378b40035478
# ╠═687296f6-8854-4042-94d4-4426a7d920c0
# ╟─96ae9360-0757-467e-94b1-a213e2c1f472
# ╠═d7b9d53b-02dc-4125-9792-d1ec12fe7feb
# ╠═28327b64-5780-472d-a223-bdb37543e04d
# ╠═3b04bab3-f9a4-4a62-84f2-2d620813b398
# ╠═eacadda4-39c2-4e02-8a88-3cb9946e807c
# ╟─0ae27c89-5254-404c-8d6b-9909bd2866b1
# ╟─3d70475b-da6c-4f42-b187-e4a51d738fc7
# ╠═95825bb2-7052-4621-8204-0b68f80f70a8
# ╠═f07cb41b-3c74-477e-9726-69614677f2af
# ╠═f9ba3e74-8aef-496f-9508-94167261d215
# ╠═08f289c8-ae1d-4bcd-a258-ebada095719c
# ╠═4ba814ef-be38-42f6-acbb-5571b4600539
# ╠═ece5bde3-58b9-46bf-bc69-b374435b2083
# ╠═9c11ad23-bb4b-46c4-8692-854e9e8370c4
# ╟─ba903df6-a43a-4224-8b49-954f8004a182
# ╠═211151a0-f160-4a96-8d5a-5069ca1037cc
# ╠═06288727-b5a3-49d7-b9bb-ee621b686b44
# ╠═73d8e907-eaad-4708-a609-54ff4ec18661
# ╠═88e89de4-57c4-42ac-9875-e127ae7f011f
# ╠═7abf8a38-1726-45e5-8926-b5e8aab401b4
# ╟─8cc873eb-9474-472f-97db-9032d9ae71c4
# ╠═53ff3472-7c9c-4213-8a16-594342dfa203
# ╠═a3a011c7-3ec4-42d6-96ad-78e9093e29e3
# ╟─d417014d-e43d-43b4-be6d-744d640b4597
# ╠═133a7a56-24a9-4235-bece-46c95d77abc4
# ╠═0e8ec2e3-b061-4c47-a1ab-530d161e0b4e
# ╠═965df445-fe86-4c84-9465-685a7e28d4a0
# ╟─51742f7b-529c-40de-ad5d-36372d6c6b3c
# ╠═85a965ac-4527-4cd2-986a-96636e2c3ff6
# ╠═c6d4ec3f-4dbf-49f0-80bb-0e0fed2c1a77
# ╟─cfe0882c-7c9e-4e9f-a6ad-09a9ee01a246
# ╟─d4495ad5-65d4-4c85-ad90-0fb2708d44ff
# ╠═f5637d42-dfbf-405c-85c1-c74adb716f71
# ╠═dbbc23e9-6470-4e30-aa65-75b2286d30a5
# ╠═16d860b0-fb02-4abc-a6ba-3a109be69945
# ╠═e8a3589d-5ab5-49c8-837a-902ef2613c4b
# ╠═b44591de-e5a7-45d6-b899-935e2cf2e7ae
# ╠═bced2733-bb4d-4ca1-b95f-b4b7154811e7
# ╟─cc6f5613-2262-40da-bf42-e448148209de
# ╠═15c01aec-d02e-4bf0-98b4-9c9fd790eb88
# ╠═3bd075ea-0ca1-4468-89b8-c0fe635a3175
# ╠═6251c6c1-b7b0-425f-af31-d14514165c81
# ╠═74172219-99dc-4509-aca6-e3533bafe4bb
# ╠═b1b7ac63-4f38-4415-9fed-e46fa793c66c
# ╠═827852e3-9c24-4b66-98c3-659246a39d3a

### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ 5d72904b-3598-45c0-8044-c9d12d829674
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ b2ea2824-69f8-4450-8113-e3bc8f08556f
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

# ╔═╡ 26d4fc3c-dc67-4f86-abe3-f2478c2b350e
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ bbcc096c-2e9c-485a-b959-6ee9fae1daf2
md"# Setup"

# ╔═╡ 03e3a699-8e0d-437b-97b6-f4a091fe2690
Plots.default(; pubfig(18)...)

# ╔═╡ 211c3cc7-1734-42f1-8131-b512704279e0
ref_families = CP.ref_families;

# ╔═╡ 97c50298-8eaa-462b-a010-3ededc02b4bf
aa_or_cod = "aa"

# ╔═╡ 4d977a9b-69ec-4301-90fc-0affbb74f54f
step_type = :gibbs

# ╔═╡ 06244ec5-d6c1-4003-b65d-79b3973955e9
begin
	fam = "PF00072"
	potts = CP.load_model(family=(fam, "potts"))
	(; L) = size(potts)
	Rmodel = ref_families[fam]["potts"]["av_sub_rate_model"][aa_or_cod][string(step_type)]
	
	Rnat = ref_families[fam]["potts"]["av_sub_rate_nat"][aa_or_cod][string(step_type)]
end

# ╔═╡ 39522635-889b-4f07-bdb4-ea486a970579
random_s0 = aa_or_cod == "aa" ? AASequence(L) : CodonSequence(L);

# ╔═╡ 002ab9d8-b89a-4caf-8278-12a5271870f2
# ╠═╡ disabled = true
#=╠═╡
aln_nat = let
	aln = read_fasta(projectdir(ref_families[fam]["alignment"]))
	if aa_or_cod == "aa"
		map(AASequence, aln)
	elseif aa_or_cod == "codon"
		map(CodonSequence, aln)
	else
		error()
	end
end
  ╠═╡ =#

# ╔═╡ 9dbb459a-bb45-4498-bdd2-d9a0a7f3fb50
md"## Eq. sample and sub. rates"

# ╔═╡ 2357fb7f-9dc9-47af-b891-f0fc394caff4
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:continuous,
		step_type=:gibbs,
		Teq=25,
		burnin=250,
		substitution_rate=250, # does not matter too much as long as Teq is large
		# in general, I do not want this func to depend on other parameters
		# to avoid running it every time
	)
	mcmc_sample(
		potts, 250, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	)
end

# ╔═╡ a80f5895-5b7e-4aff-8235-ae38f41b18ec
energies_eq = map(s -> energy(s, potts), eq_sample.sequences)

# ╔═╡ ac145b8f-2137-4a5b-831f-baa1feb8ef9b
R_values = map(eq_sample.sequences) do s
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	sum(Q) / Rmodel * L
end

# ╔═╡ ee615ecf-f070-445d-b4fc-2fab03ffa23d
let p = plot()
	density!(R_values/L, label="")
	vline!([mean(R_values)/L], line=(:black, :dash), label="mean")
	plot!(
		xlabel="Total substitution rate / L",
		title="Using equilibrium sequences"
	)
end

# ╔═╡ 4ee76398-1985-437d-836d-29623ce851a2
eq_sequences_idx_by_R = sortperm(R_values)

# ╔═╡ ac2f5ffc-afa4-46b2-904a-ebcf28f2d7f4
md"""
## Initial sequences and chains
"""

# ╔═╡ ca055e7e-7ec0-4238-b4c2-976fb544bc51
init_sequences = let
	slowest, fastest = eq_sequences_idx_by_R[25], eq_sequences_idx_by_R[end-25]
	[eq_sample.sequences[slowest], eq_sample.sequences[fastest]]
end

# ╔═╡ a854dd5d-e2eb-4b08-b8fb-20018de63a4c
begin
	n_chains = 10
	Teq_chains = 10/L
	M_chains = 500
end

# ╔═╡ cd24ae16-17e8-4c96-b00f-1357539ce982
chain_params = SamplingParameters(;
	sampling_type=:continuous,
	step_type,
	Teq=Teq_chains,
	burnin=0,
	substitution_rate=Rmodel,
)

# ╔═╡ 418645bc-0895-469c-92c9-66724ef52c8d
begin
	pal = palette(:bluesreds, length(init_sequences))
	thinline = (2, 0.15)
	thickline = (5)
end

# ╔═╡ af5653e9-fe5a-4849-a457-37ce90b7c6d6
md"""
# Utils
"""

# ╔═╡ b59dacf9-fb07-45bd-a3ee-4a309d352058
function total_substitution_rate(sequence, potts, step_type)
	return sum(PottsEvolver.transition_rates(sequence, potts, step_type)) / Rmodel
end

# ╔═╡ 64259f87-e6fc-48c1-9b15-ec794a949639
R_init_sequences = map(init_sequences) do s0
	total_substitution_rate(s0, potts, step_type)
end

# ╔═╡ 1378e809-46bd-4c7d-a059-d63aad19e9fa
chains = let
	# simulate chains
	chains = mapreduce(vcat, init_sequences) do s0
		_chains = map(1:n_chains) do _
			X = PottsEvolver.mcmc_sample(
				potts, M_chains, s0, chain_params; alignment_output=false
			)
		end
		R0 = round(total_substitution_rate(s0, potts, step_type); digits=5)
		
		DataFrame(
			init=[copy(s0) for _ in 1:n_chains], 
			R_init=[R0 for _ in 1:n_chains],
			chains=_chains,
		)
	end

	# compute observables
	@transform! chains begin
		@byrow :tvals = :chains.tvals # for easier access
		@byrow :energy = map(s -> PottsEvolver.energy(s, potts), :chains.sequences)
		@byrow :hamming_init = map(:chains.sequences) do s
			hamming(:init, s; source=Symbol("aa"))
		end
		@byrow :R = map(:chains.sequences) do s
			total_substitution_rate(s, potts, step_type)
		end
	end
end;

# ╔═╡ fefd73b3-64b5-41f8-84d7-bb4567b2394c
averaged_chains = @chain chains begin
	@groupby(:init, :R_init)
	@combine _ begin
		:tvals = (mean(:tvals),) # all times have to be the same for this to work!
		:energy = (mean(:energy),)
		:hamming_init = (mean(:hamming_init),)
		:R = (mean(:R),)
	end
	@transform! begin
		@byrow :tvals = :tvals[1]
		@byrow :energy = :energy[1]
		@byrow :hamming_init = :hamming_init[1]
		@byrow :R = :R[1]
	end
end;

# ╔═╡ 03a674ed-bddb-4dde-94cd-547675f58ad5
let p = plot()
	
	measure = (:hamming_init, "hamming to init")

	for (i, gdf) in enumerate(@groupby(chains, :init))
		color = pal[i]
		R = round(first(gdf.R_init), sigdigits=3)
		for r in eachrow(gdf)
			plot!(
				r.tvals, getproperty(r, measure[1]);
				color, line=thinline, label="",
			)
		end

		plot!(
			averaged_chains.tvals[i], getproperty(averaged_chains, measure[1])[i];
			color, line=thickline, label = "R=$R",
		)
	end
	
	plot!(
		xlabel="time",
		ylabel=measure[2],
		xlim=(1e-2, :auto),
		xscale=:log10,
	)
end

# ╔═╡ 3d54dc08-e090-456c-b47a-b9117c27fd9c
let p = plot()
	pal = palette(:bluesreds, length(init_sequences))
	measure = (:energy, "Energy")

	for (i, gdf) in enumerate(@groupby(chains, :init))
		color = pal[i]
		R = round(first(gdf.R_init), sigdigits=3)
		for r in eachrow(gdf)
			plot!(
				r.tvals, getproperty(r, measure[1]);
				color, line=thinline, label="",
			)
		end

		plot!(
			averaged_chains.tvals[i], getproperty(averaged_chains, measure[1])[i];
			color, line=thickline, label = "R=$R",
		)
	end
	
	plot!(
		xlabel="time",
		ylabel=measure[2],
	)
end

# ╔═╡ e2bb140c-03fd-41cf-9a34-f4418d3d7543
let p = plot()
	pal = palette(:bluesreds, length(init_sequences))
	measure = (:R, "Substitution rate")

	for (i, gdf) in enumerate(@groupby(chains, :init))
		color = pal[i]
		R = round(first(gdf.R_init), sigdigits=3)
		for r in eachrow(gdf)
			plot!(
				r.tvals, getproperty(r, measure[1]);
				color, line=thinline, label="",
			)
		end

		plot!(
			averaged_chains.tvals[i], getproperty(averaged_chains, measure[1])[i];
			color, line=thickline, label = "R=$R",
		)
	end
	
	plot!(
		xlabel="time",
		ylabel=measure[2],
	)
end

# ╔═╡ 972d20a5-b994-43f3-86c8-53823e1dbbf2
function gaussian_smoothing(tvals, xvals, tticks; σ=0.)
	if σ==0.
		error("need to set σ")
	end

	
	return map(tticks) do t
		Z = 0.
		X = 0.
		for (ti, xi) in zip(tvals, xvals)
			if abs(t-ti) < 3*σ
				w = exp(-(t-ti)^2/2*σ)
				Z += w
				X += xi*w
			end
		end
		Z == 0. ? missing : X/Z
	end
end

# ╔═╡ Cell order:
# ╠═5d72904b-3598-45c0-8044-c9d12d829674
# ╠═b2ea2824-69f8-4450-8113-e3bc8f08556f
# ╟─bbcc096c-2e9c-485a-b959-6ee9fae1daf2
# ╠═26d4fc3c-dc67-4f86-abe3-f2478c2b350e
# ╠═03e3a699-8e0d-437b-97b6-f4a091fe2690
# ╠═211c3cc7-1734-42f1-8131-b512704279e0
# ╠═97c50298-8eaa-462b-a010-3ededc02b4bf
# ╠═4d977a9b-69ec-4301-90fc-0affbb74f54f
# ╠═06244ec5-d6c1-4003-b65d-79b3973955e9
# ╠═39522635-889b-4f07-bdb4-ea486a970579
# ╠═002ab9d8-b89a-4caf-8278-12a5271870f2
# ╟─9dbb459a-bb45-4498-bdd2-d9a0a7f3fb50
# ╠═2357fb7f-9dc9-47af-b891-f0fc394caff4
# ╠═a80f5895-5b7e-4aff-8235-ae38f41b18ec
# ╠═ac145b8f-2137-4a5b-831f-baa1feb8ef9b
# ╟─ee615ecf-f070-445d-b4fc-2fab03ffa23d
# ╠═4ee76398-1985-437d-836d-29623ce851a2
# ╟─ac2f5ffc-afa4-46b2-904a-ebcf28f2d7f4
# ╠═ca055e7e-7ec0-4238-b4c2-976fb544bc51
# ╠═64259f87-e6fc-48c1-9b15-ec794a949639
# ╠═a854dd5d-e2eb-4b08-b8fb-20018de63a4c
# ╠═cd24ae16-17e8-4c96-b00f-1357539ce982
# ╠═1378e809-46bd-4c7d-a059-d63aad19e9fa
# ╠═fefd73b3-64b5-41f8-84d7-bb4567b2394c
# ╠═418645bc-0895-469c-92c9-66724ef52c8d
# ╟─03a674ed-bddb-4dde-94cd-547675f58ad5
# ╟─3d54dc08-e090-456c-b47a-b9117c27fd9c
# ╟─e2bb140c-03fd-41cf-9a34-f4418d3d7543
# ╟─af5653e9-fe5a-4849-a457-37ce90b7c6d6
# ╠═b59dacf9-fb07-45bd-a3ee-4a309d352058
# ╠═972d20a5-b994-43f3-86c8-53823e1dbbf2

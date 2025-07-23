### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ 576dae9f-400c-4056-88b8-0d6ce8defb78
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ f12d07d8-92dd-4e71-850e-531f3fa43941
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

# ╔═╡ a32bce67-d209-41d6-bff0-d743a576872f
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 1f2cf52f-afb4-45f7-a739-3651e625c345
Plots.default(; pubfig(18)...)

# ╔═╡ 6d390396-c621-4ea8-b593-b970622c43fe
mm = Plots.PlotMeasures.mm

# ╔═╡ 5e7c892e-2d05-4052-ab0b-cb0229fee7bf
function Omega(sequences, model, step_type)
	return if sum(model.J) ≈ 0. # profile: use just one sequence
		mean(CP.Ri_context(sequences[1], model, step_type))
	else # potts: need to average over sequences
		mean(sequences) do sequence
			mean(CP.Ri_context(sequence, model, step_type))
		end
	end
end

# ╔═╡ 51d5255d-31cf-413b-b580-7a950e7844c3
function load_sequence_and_models(family; M_max=1000)
	profile = CP.load_model(family=(family, "profile"))
	potts = CP.load_model(family=(family, "potts"))

	fastafile = projectdir(CP.ref_families[family]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	if size(aln, 2) > M_max 
		aln = BioSequenceMappings.subsample_random(aln, M_max)
	end
	# natural as vector of AASequence
	natural = map(AASequence, aln)

	return potts, profile, natural
end

# ╔═╡ a8761b07-33b4-48a1-b07b-622aef303e2a
function _make_omega_plot(Ω_potts, Ω_profile; kwargs...)
	step_types = sort(collect(keys(Ω_potts)))
	Ω_potts = map(s -> Ω_potts[s], step_types)
	Ω_profile = map(s -> Ω_profile[s], step_types)
	p = plot()
	groupedbar!(
		string.(step_types), hcat(Ω_potts, Ω_profile);
		label=["Potts" "Profile"], lw=2, 
	)
	plot!(;
		ylabel="Ω", 
		kwargs...
	)

	return p
end

# ╔═╡ d64b114d-d1e3-4e22-bfe2-0e6c1ff48964
function make_omega_plot(family)
	potts, profile, natural = load_sequence_and_models(family)
	step_types = [:gibbs, :glauber, :metropolis, :sqrt]
	Ω_potts = Dict(s => Omega(natural, potts, s) for s in step_types)
	Ω_profile = Dict(s => Omega(natural, profile, s) for s in step_types)

	_make_omega_plot(Ω_potts, Ω_profile; title=family)
end

# ╔═╡ 1736a0b2-3d3f-4a24-87b4-eaa2e8cd14ff
for family in ["PF00072"]
	p = make_omega_plot(family)
	plot!(p, dpi=250)
	savefig(plotsdir("article/SI/omega_$(family).pdf"))
end

# ╔═╡ 444cdfe6-86d2-47eb-8d08-30ef7a3c3141
begin
	family = "PF00072"
	potts, profile, natural = load_sequence_and_models(family)
	step_types = [:gibbs, :glauber, :metropolis, :sqrt]
	Ω_potts = Dict(s => Omega(natural, potts, s) for s in step_types)
	Ω_profile = Dict(s => Omega(natural, profile, s) for s in step_types)

	
end

# ╔═╡ b83271e0-1330-4272-8ac4-bfbfe300374d
_make_omega_plot(Ω_potts, Ω_profile; title=family)

# ╔═╡ Cell order:
# ╠═576dae9f-400c-4056-88b8-0d6ce8defb78
# ╠═f12d07d8-92dd-4e71-850e-531f3fa43941
# ╠═a32bce67-d209-41d6-bff0-d743a576872f
# ╠═1f2cf52f-afb4-45f7-a739-3651e625c345
# ╠═6d390396-c621-4ea8-b593-b970622c43fe
# ╠═5e7c892e-2d05-4052-ab0b-cb0229fee7bf
# ╠═51d5255d-31cf-413b-b580-7a950e7844c3
# ╠═d64b114d-d1e3-4e22-bfe2-0e6c1ff48964
# ╠═a8761b07-33b4-48a1-b07b-622aef303e2a
# ╠═1736a0b2-3d3f-4a24-87b4-eaa2e8cd14ff
# ╠═444cdfe6-86d2-47eb-8d08-30ef7a3c3141
# ╠═b83271e0-1330-4272-8ac4-bfbfe300374d

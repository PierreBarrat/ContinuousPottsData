### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ 3a779f55-0706-45a1-9637-72e42ff2710f
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ a585edb8-3d7f-40e8-9215-91d0874d4720
begin
	using BioSequenceMappings
	using Chain
	using ContinuousPotts
	using DataFrames
	using DataFramesMeta
	using Distributions
	using LaTeXStrings
	using PottsEvolver
	using StatsBase
	using StatsPlots
end

# ╔═╡ a9293b98-7760-430c-84f3-de2e097f8477
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 72e523d7-1aef-4f07-b5cc-b9948e53eeb4
mm = Plots.PlotMeasures.mm

# ╔═╡ c3c2fb16-419e-46fe-bdc3-ec336169548a
Plots.default(; pubfig(18)...)

# ╔═╡ 20ff5c48-2d6d-4472-bc9b-78eb75ae0026
ref_step_type = :glauber

# ╔═╡ 18531dd0-b2f3-4f01-b1d8-7d0bdd4c16cf
step_types = [:glauber, :metropolis, :sqrt, :mutsel, :gibbs]

# ╔═╡ 0253b802-b25b-4478-9c86-c8c65a27aeb3
family = "PF00072"

# ╔═╡ ab14cc56-0ad7-4b1b-81d5-392efbf601ba
potts = CP.load_model(; family=(family, "potts"));

# ╔═╡ a6f065e8-49eb-462c-a91c-c26553f69bff
natural = let
	fasta = projectdir(CP.ref_families[family]["alignment"])
	aln = @chain fasta read_fasta subsample_random(1000) map(AASequence, _)
end

# ╔═╡ 534d2355-b71f-4727-b103-b68dca664e50
Rseq = let
	R = Dict()
	for s in step_types
		Rvals = map(x -> CP.unscaled_total_substitution_rate(x, potts, s), natural)
		Ω = mean(Rvals)
		R[s] = Rvals / Ω
	end
	R
end

# ╔═╡ 005cda91-7c05-4f0b-95a1-10474679fab0
plts = map(Iterators.filter(!=(ref_step_type), step_types)) do s
	p = scatter(
		Rseq[ref_step_type], Rseq[s];
		label="", marker=(8, stroke(1.0)), alpha=.5, 
	)
	Rmax = maximum(vcat(Rseq[ref_step_type], Rseq[s]))
	plot!([0, Rmax], [0, Rmax], label="", line=(:black, :dash))
	plot!(
		xlabel=L"R(\mathbf{a}) - " * uppercasefirst(string(ref_step_type)),
		ylabel=L"R(\mathbf{a}) - " * uppercasefirst(string(s)),
		
	)
end

# ╔═╡ 3561dea6-1fe1-409e-87b3-810f13d3b8c4
let 
	p = plot(
		plts...;
		layout=grid(1, 4),
		size=(1500, 450),
		dpi=250,
		gridalpha=.05,
		margin=10mm,
	)
	savefig(
		p, plotsdir("article/SI/Rseq_different_step_types.pdf")
	)
	p
end

# ╔═╡ 84848ff7-3dee-4631-8f1f-72b4d9529a90
plts[2]

# ╔═╡ Cell order:
# ╠═3a779f55-0706-45a1-9637-72e42ff2710f
# ╠═a585edb8-3d7f-40e8-9215-91d0874d4720
# ╠═a9293b98-7760-430c-84f3-de2e097f8477
# ╠═72e523d7-1aef-4f07-b5cc-b9948e53eeb4
# ╠═c3c2fb16-419e-46fe-bdc3-ec336169548a
# ╠═20ff5c48-2d6d-4472-bc9b-78eb75ae0026
# ╠═18531dd0-b2f3-4f01-b1d8-7d0bdd4c16cf
# ╠═0253b802-b25b-4478-9c86-c8c65a27aeb3
# ╠═ab14cc56-0ad7-4b1b-81d5-392efbf601ba
# ╠═a6f065e8-49eb-462c-a91c-c26553f69bff
# ╠═534d2355-b71f-4727-b103-b68dca664e50
# ╠═005cda91-7c05-4f0b-95a1-10474679fab0
# ╠═3561dea6-1fe1-409e-87b3-810f13d3b8c4
# ╠═84848ff7-3dee-4631-8f1f-72b4d9529a90

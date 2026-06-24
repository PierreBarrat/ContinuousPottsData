### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ d5d955dd-bd73-418a-b828-4c087bd07e28
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ f9778b99-f5bf-4865-ba9e-a65b015c0b0e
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

# ╔═╡ 6194c529-ab77-4915-95d3-5518c575f2c9
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ af5f651c-df9e-4032-a3d7-55d02c5ca2dc
mm = Plots.PlotMeasures.mm

# ╔═╡ 35baadc0-1710-4825-b5b8-7d24f38c907d
Plots.default(; pubfig(18)...)

# ╔═╡ ff3102c2-d53a-4db3-8c07-cbd70a566723
step_types = [:metropolis, :sqrt, :mutsel, :gibbs]

# ╔═╡ 1af2fcc2-bd6e-42f6-8b35-f7325a2a8432
family = "PF00072"

# ╔═╡ 7a15eb36-6f51-4735-8bee-76482befda9b
potts = CP.load_model(; family=(family, "potts"));

# ╔═╡ 1117c076-4976-4b11-a5e9-6e0abe733ad7
natural = let
	fasta = projectdir(CP.ref_families[family]["alignment"])
	aln = @chain fasta read_fasta subsample_random(1000) map(AASequence, _)
end

# ╔═╡ 5d0a22fc-f830-49c9-b44c-1ba0f51f69aa
function compute_Ri(sequences, model, step_type)
	# The average rate is the same as the average of R_context over sequences
	R_av = mean(sequences) do sequence
		CP.Ri_context(sequence, model, step_type)
	end
	
	# normalizing: average rate should be one 
	Ω = mean(R_av)
	R_av ./= Ω
	
	return R_av
end

# ╔═╡ 1a490d5e-4f9e-4213-b207-b04a2af6a7cc
function make_Ri_distribution(Rvals)
	bins = range(minimum(Rvals), maximum(Rvals), length=15)
	p = histogram(Rvals; bins, label="", normalize=:pdf)
	
	# Gamma fit (automatically mean 1 with mle)
	G = fit(Gamma, Rvals)
	α = round(G.α; sigdigits=2)
	xvals = range(minimum(Rvals), maximum(Rvals)*1.1, length=1000)
	plot!(xvals, pdf.(G, xvals); label="Gamma fit - α=$α)", line=(:black, :dash), lw=3)

	# use the Gamma fit for ymax -- clunky but let's see
	ymax = 1.3 * maximum(x->pdf(G, x), xvals)
	plot!(
		xlabel=L"\left\langle R_i^{potts}\right\rangle",
		xlim=(-0.025, :auto),
		ylim=(:auto, ymax)
	)
	
	return p
end

# ╔═╡ 74945253-8679-4b88-b8c6-a27c5cbd61aa
Ri = Dict(s => compute_Ri(natural, potts, s) for s in step_types)

# ╔═╡ 05ada462-3108-477c-94e5-ee23ec4c3cea
plts = map(step_types) do s
	p = make_Ri_distribution(Ri[s])
	_, ymax = ylims(p)
	plot!(
		title=uppercasefirst(string(s)), 
		labelfontsize=22,
		ylim=(0, 1.2*ymax),
	)
end

# ╔═╡ 7fded5c1-adb8-4ba1-9971-64a792805d8f
let 
	p = plot(
		plts...;
		layout=grid(2, 2),
		size=(1000, 1000),
		margin=5mm,
		dpi=250,
		gridalpha=.05,
	)
	savefig(p, plotsdir("article/SI/Ri_distribution_step_types.pdf"))
	p
end

# ╔═╡ Cell order:
# ╠═d5d955dd-bd73-418a-b828-4c087bd07e28
# ╠═f9778b99-f5bf-4865-ba9e-a65b015c0b0e
# ╠═6194c529-ab77-4915-95d3-5518c575f2c9
# ╠═af5f651c-df9e-4032-a3d7-55d02c5ca2dc
# ╠═35baadc0-1710-4825-b5b8-7d24f38c907d
# ╠═ff3102c2-d53a-4db3-8c07-cbd70a566723
# ╠═1af2fcc2-bd6e-42f6-8b35-f7325a2a8432
# ╠═7a15eb36-6f51-4735-8bee-76482befda9b
# ╠═1117c076-4976-4b11-a5e9-6e0abe733ad7
# ╠═5d0a22fc-f830-49c9-b44c-1ba0f51f69aa
# ╠═1a490d5e-4f9e-4213-b207-b04a2af6a7cc
# ╠═74945253-8679-4b88-b8c6-a27c5cbd61aa
# ╠═05ada462-3108-477c-94e5-ee23ec4c3cea
# ╠═7fded5c1-adb8-4ba1-9971-64a792805d8f

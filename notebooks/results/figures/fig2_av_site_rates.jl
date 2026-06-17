### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ 0331c17b-6e10-456a-823c-9f64fb50ac08
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 8c22d2da-183a-4583-83f1-fc035c18e11f
begin
	using BioSequenceMappings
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

# ╔═╡ 272c1c87-d8de-4396-bedf-1e43a3e4f108
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ c3b1d980-4e6d-44a1-a39c-12311945f51b
Plots.default(; pubfig(18)...)

# ╔═╡ 9162ffac-9669-4b20-8131-8895d210786d
mm = Plots.PlotMeasures.mm

# ╔═╡ fa3ce73f-d3ef-484c-b329-520a2fa06596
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

# ╔═╡ 005608d2-3bda-4988-b0ab-129bae6b0c3e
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

# ╔═╡ f36e2ced-acd9-40d0-a43d-e7e340265a5e
function position_entropies(sequences)
	aln = Alignment(sequences)
	π = site_specific_frequencies(aln)
	map(entropy, eachcol(π))
end

# ╔═╡ 679f3401-b131-4a52-a73e-0a002b1343e1
function make_scatter_potts_v_prof(
	Ri_profile, Ri_potts; marker_args=(markerstrokewidth=0, markeralpha=.5)
)
	p = scatter(Ri_profile, Ri_potts; label="", marker_args...)
	plot!(
		[extrema(Ri_potts)...], [extrema(Ri_potts)...]; 
		line=(:black, :dash), label=""
	)
	plot!(
		xlabel=L"\left\langle R_i^{prof}\right\rangle",
		ylabel=L"\left\langle R_i^{potts}\right\rangle",
	)

	return p
end

# ╔═╡ bb3b8e66-3547-4407-88a7-71b6fbd5b483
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

# ╔═╡ efdbde44-c8e6-4ff8-b99a-80e7882ba97d
function make_Ri_vs_conservation(
	Rvals, sequences; marker_args=(markerstrokewidth=0, markeralpha=.5)
)
	S = position_entropies(sequences)
	p = scatter(S, Rvals; label="", marker_args...)
	plot!(
		ylabel=L"\left\langle R_i^{potts}\right\rangle",
		xlabel="Position entropy", 
	)
end

# ╔═╡ 92ef935d-4b57-4fe8-90b6-bed89b5a721e
function make_layout(
	Ri_potts, Ri_profile, natural; 
	marker_args=(markerstrokewidth=1, alpha=.75)
)
	p1 = make_scatter_potts_v_prof(Ri_profile, Ri_potts; marker_args)
	p2 = make_Ri_vs_conservation(Ri_potts, natural; marker_args)
	p3 = make_Ri_distribution(Ri_potts)
	p = plot(
		p1, p2, p3;
		layout=grid(1, 3),
		size=(1800, 600),
		left_margin=12mm,
		bottom_margin=15mm,
		dpi=250,
		labelfontsize=20,
		gridalpha=.1
	)

	return p
end

# ╔═╡ 3bd91b4e-65d9-49ef-98da-7ddbc78f3f0f
function make_figure_2(family, step_type)
	potts, profile, natural = load_sequence_and_models(family)
	Ri_potts = compute_Ri(natural, potts, :glauber)
	Ri_profile = compute_Ri(natural, profile, :glauber)

	marker_args=(markerstrokewidth=1, alpha=.75)
	p = make_layout(Ri_potts, Ri_profile, natural; marker_args)
	
	return p
end

# ╔═╡ 596aadcf-7f2f-489f-9565-5f1ca12fb166
let
	p = make_figure_2("PF00072", :glauber) # in the main text
	savefig(p, projectdir("plots/article/main_text", "figure2.pdf"))
	p
end

# ╔═╡ f935181f-2717-4ecd-b7a3-2af51b7c951e
other_families = ["PF00595", "PF13354"]

# ╔═╡ 8abc1148-8ee6-48d3-b1df-62466c12478e
for family in other_families
	p = make_figure_2(family, :glauber) # in the main text
	savefig(p, projectdir("plots/article/SI", "figure2_$(family).pdf"))
end

# ╔═╡ Cell order:
# ╠═0331c17b-6e10-456a-823c-9f64fb50ac08
# ╠═8c22d2da-183a-4583-83f1-fc035c18e11f
# ╠═272c1c87-d8de-4396-bedf-1e43a3e4f108
# ╠═c3b1d980-4e6d-44a1-a39c-12311945f51b
# ╠═9162ffac-9669-4b20-8131-8895d210786d
# ╠═fa3ce73f-d3ef-484c-b329-520a2fa06596
# ╠═005608d2-3bda-4988-b0ab-129bae6b0c3e
# ╠═f36e2ced-acd9-40d0-a43d-e7e340265a5e
# ╠═679f3401-b131-4a52-a73e-0a002b1343e1
# ╠═bb3b8e66-3547-4407-88a7-71b6fbd5b483
# ╠═efdbde44-c8e6-4ff8-b99a-80e7882ba97d
# ╠═92ef935d-4b57-4fe8-90b6-bed89b5a721e
# ╠═3bd91b4e-65d9-49ef-98da-7ddbc78f3f0f
# ╠═596aadcf-7f2f-489f-9565-5f1ca12fb166
# ╠═f935181f-2717-4ecd-b7a3-2af51b7c951e
# ╠═8abc1148-8ee6-48d3-b1df-62466c12478e

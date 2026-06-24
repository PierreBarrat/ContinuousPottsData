### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ 8173fd5a-6e1a-483e-9289-f233ef2857d3
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 91df7da1-0c45-4c32-8600-93378bc2ffa2
begin
	using BioSequenceMappings
	using DataFrames
	using DataFramesMeta
	using Distributions
	using LaTeXStrings
	using PottsEvolver
	using StatsBase
	using StatsPlots
end

# ╔═╡ 738ef205-b9de-4e31-906c-591224fd45f9
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ dd994762-3da3-4279-ac6d-f31a39fd4183
mm = Plots.PlotMeasures.mm

# ╔═╡ bfcf6915-af0d-43b0-b34c-9db17038785d
Plots.default(; pubfig(18)...)

# ╔═╡ 8784a38f-24c5-4c23-a48f-a556a14d5c95
function load_data(family, step_type)
	datafile = datadir("figures/fig3", "$(family)_$(step_type).jld2")
	if !isfile(datafile)
		error("""Could not find $datafile. 
			Run script `fig3/generate_data_fig3.jl` for this family and step type"""
		)
	end
	return wload(datafile)
end

# ╔═╡ 0c80e801-42b4-4ad7-af82-908076ad9f99
function do_plot(
	family; 
	ref_step_type=:glauber, 
	step_types=[:metropolis, :sqrt, :mutsel, :gibbs], 
	kwargs...
)
	ranking_ref = Float64.(load_data(family, ref_step_type)["site_ranking"])
	plts = map(step_types) do s
		ranking = Float64.(load_data(family, s)["site_ranking"])
		p = scatter(
			sortperm(ranking_ref), sortperm(ranking);
			label=round(cor(sortperm(ranking_ref), sortperm(ranking)); sigdigits=3),
			ylabel="Ranking - $s",
			xlabel="Ranking - $(ref_step_type)",
			markerstrokewidth=.1,
			alpha=.75,
		)
	end

	p = plot(
		plts...;
		layout=grid(1, 4),
		size=(2400, 600),
		margin=15mm,
		dpi=250,
		gridalpha=.1
	)

	savefig(
		p, plotsdir("article/SI/ranking_diff_steptypes_$(family).pdf")
	)
	return p
end

# ╔═╡ d49ddd8a-3041-48a1-9591-bbfc37d59b7c
md"""
Why use `sortperm` to compare the rankings? 
The `ranking` variable is an array $[r_1, r_2, \ldots]$ with $r_1$ being the top ranked site, $r_2$ the second, etc ... 

Plotting the ranking against each other is not very informative. Imagine the first two top sites in one ranking are $13$ and $42$, and they are invereted in the second ranking. This is not a large difference in terms of how different the rankings are, but this will plot a point at coordinates $(13, 42)$ and another at $(42, 13)$. If a few inversions like this happen, the scatter plot looks essentially random.

A better way is to have a vector $[x_1, x_2, \ldots]$ where $x_1$ is the rank of position $1$. This way, when coming at the $13$th element of the vector, a point at coordinates $(1,2)$ will be displayed. When coming at coordinate $42$, there will be another point at coordinates $(2,1)$. 
"""

# ╔═╡ cb0a8779-faf2-4db5-aa57-7b786becbabb
do_plot("PF00072")

# ╔═╡ Cell order:
# ╠═8173fd5a-6e1a-483e-9289-f233ef2857d3
# ╠═91df7da1-0c45-4c32-8600-93378bc2ffa2
# ╠═738ef205-b9de-4e31-906c-591224fd45f9
# ╠═dd994762-3da3-4279-ac6d-f31a39fd4183
# ╠═bfcf6915-af0d-43b0-b34c-9db17038785d
# ╠═8784a38f-24c5-4c23-a48f-a556a14d5c95
# ╠═0c80e801-42b4-4ad7-af82-908076ad9f99
# ╟─d49ddd8a-3041-48a1-9591-bbfc37d59b7c
# ╠═cb0a8779-faf2-4db5-aa57-7b786becbabb

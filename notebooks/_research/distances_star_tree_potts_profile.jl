### A Pluto.jl notebook ###
# v0.20.5

using Markdown
using InteractiveUtils

# ╔═╡ 16f4fa79-b5d0-41f9-8826-b2d74e3be0a1
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ c56c4da5-7984-48bf-869f-473f7a18357e
begin
	using BioSequenceMappings
	using DataFrames, DataFramesMeta
	using JLD2
	using PottsEvolver
	using ContinuousPotts
	using StatsPlots
	using StatsBase
	using YAML
end

# ╔═╡ 4a1ab69b-0ee2-472a-a162-e199e418ae00
begin
	include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))
	Plots.default(; pubfig(18)...)
end

# ╔═╡ ea5e80f2-123a-44db-bad9-19826e879e64
mm = Plots.PlotMeasures.mm

# ╔═╡ 9bdeb179-4b9e-4447-8e2a-1541ddbf5e0c
family = "PF00072"

# ╔═╡ 2bb32b7b-b372-460f-bab4-b9710aadccfc
folder = let
	f = readdir(
		datadir("simulated/phylogeny/distance_matrix_star_tree_profdist/$(family)");
		join=true,
	)
	@info map(g -> joinpath(splitpath(g)[end-1:end]), f)
	@info joinpath(splitpath(last(f))[end-3:end])
	first(f)
end

# ╔═╡ 4da8727e-369f-496e-9f15-c06948e74565
potts = CP.load_model(family=(family, "potts"));

# ╔═╡ 58facbf1-fefc-4161-ad6d-1c7d61219a33
md"""
# Figures
"""

# ╔═╡ 59abc88a-ebd8-42e4-aa2b-9bc2f0dc3fa4
md"""
# Utils
"""

# ╔═╡ bc87252b-79d7-484f-8678-24f2fb414963
function total_transition_rate(sequence, potts, step_type=:glauber)
	R_potts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
	(;L) = size(potts)
	return sum(PottsEvolver.transition_rates(sequence, potts, step_type)) / R_potts*L
end

# ╔═╡ 06eae98f-4a60-4f91-b9ad-14c7ed005ded
begin
	@load joinpath(folder, "data.jld2") data dmat_real parameters
	parameters = convert(Dict{String, Any}, parameters) 
	@unpack step_type = parameters
	
	@transform!(data, @byrow :Rinit = total_transition_rate(:root, potts))
end;

# ╔═╡ 49000dbb-edbb-4db3-a48d-0e9363ef7c99
dbins, dvals = let
	# real distance values
	d = sort(unique(round.(dmat_real; sigdigits=5)))
	@info d
	# edges around them
	x = zeros(length(d)+1)
	x[2:end-1] .= (d[2:end] + d[1:end-1])/2
	x[1] = d[1]-(d[2]-d[1])/2
	x[end] = d[end] + (d[end]-d[end-1])/2
	
	x, d
end

# ╔═╡ 2f0d5bc1-bb56-4574-ba88-ca025410c261
evolvers = unique(data.evolver)

# ╔═╡ 8bd86a2b-bdd8-47df-b767-0bad87af2a4a
gdf = groupby(data, :root);

# ╔═╡ 236b0f57-192f-459b-8795-e6f2f9032541
plts = map(collect(gdf)) do df
	p = plot()
	Rinit = df.Rinit[1]

	p = plot()
	for evolver in evolvers
		row = @subset df :evolver .== evolver
		_, y_av, y_std, n = CP.hist_smooth(dmat_real, row.dmat[1], dbins)
		plot!(dvals, y_av, label=evolver)
	end
	plot!([0,1], [0,1], line=(:black, :dash), label="")
	plot!(
		xlabel="Real distance",
		ylabel="Inferred distance",
		title="R=$(round(Rinit; sigdigits=3))",
	)
end

# ╔═╡ 43ccb1c4-2cda-47fd-b112-419139c346e1
plot(
	plts...; 
	layout=grid(1,3), size=(1500, 500), 
	bottom_margin=10mm, left_margin=10mm,
	plot_title=step_type,
)

# ╔═╡ Cell order:
# ╠═16f4fa79-b5d0-41f9-8826-b2d74e3be0a1
# ╠═c56c4da5-7984-48bf-869f-473f7a18357e
# ╠═4a1ab69b-0ee2-472a-a162-e199e418ae00
# ╠═ea5e80f2-123a-44db-bad9-19826e879e64
# ╠═2bb32b7b-b372-460f-bab4-b9710aadccfc
# ╠═4da8727e-369f-496e-9f15-c06948e74565
# ╠═9bdeb179-4b9e-4447-8e2a-1541ddbf5e0c
# ╠═06eae98f-4a60-4f91-b9ad-14c7ed005ded
# ╠═49000dbb-edbb-4db3-a48d-0e9363ef7c99
# ╠═2f0d5bc1-bb56-4574-ba88-ca025410c261
# ╟─58facbf1-fefc-4161-ad6d-1c7d61219a33
# ╠═8bd86a2b-bdd8-47df-b767-0bad87af2a4a
# ╠═236b0f57-192f-459b-8795-e6f2f9032541
# ╠═43ccb1c4-2cda-47fd-b112-419139c346e1
# ╠═59abc88a-ebd8-42e4-aa2b-9bc2f0dc3fa4
# ╠═bc87252b-79d7-484f-8678-24f2fb414963

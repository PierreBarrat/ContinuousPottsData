### A Pluto.jl notebook ###
# v0.20.9

using Markdown
using InteractiveUtils

# ╔═╡ 6d31e8ec-c765-426c-be50-e0c3c8a81a69
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 4741ea54-53ca-4390-aec8-d09a8a0406bd
begin
	using BioSequenceMappings
	using ContinuousPotts
	using DataFrames
	using DataFramesMeta
	using EasyFit
	using LinearAlgebra
	using JLD2
	using PottsEvolver
	using RollingFunctions
	using StatsBase
	using StatsPlots
end

# ╔═╡ 488dc21f-8e4f-4c88-a49e-12b9d1880dc4
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 4306b7f3-9600-4d89-93a7-37e5f56b537a
Plots.default(; pubfig(18)...)

# ╔═╡ 5b24ca39-efb0-44b6-bbc5-bce43a18e8f7
data = let
	f = datadir("simulated/pairs/PF00072/sequence_pairs.jld2")
	dat = wload(f)["data"]
	sort!(dat, [:Δt])
	@transform!(dat, @byrow :hamming = hamming(:s1, :s2))
end

# ╔═╡ 20fc2b1e-e589-4081-953a-77290f0e1aa9
size(data)

# ╔═╡ a5b8ef4e-1a96-4326-9d11-6ca9866e9bb3
names(data)

# ╔═╡ f7f3a237-737c-43fc-ba1e-e80aa33d927f
L = length(first(data.s1))

# ╔═╡ 60a8eeac-3f7c-4631-98b7-8c652f4913e4
let p = plot()
	gdf = @groupby data [:step_type, :model]
	for (gr, df) in pairs(gdf)
		x, y, σy = CP.movavg_smooth(df.Δt, df.n_substitutions/L)
		plot!(
			x, y, label="$(gr.step_type) - $(gr.model)",
		)
	end
	plot!([0,2], [0,2], label="", line=(:black, :dash))
	plot!(
		xlabel="Δt real",
		ylabel="Number of substitutions",
	)
end

# ╔═╡ b24e065c-b478-469e-a587-99c89e47fba6
let p = plot()
	gdf = @groupby data [:step_type, :model]
	for (gr, df) in pairs(gdf)
		x, y, σy = CP.movavg_smooth(df.Δt, df.Δt_inf; window=100)
		plot!(
			x, y, label="$(gr.step_type) - $(gr.model)",
		)
	end
	plot!([0,2], [0,2], label="", line=(:black, :dash))
end

# ╔═╡ e000a886-d58a-4ca0-86b9-6f1800dc73fe
fam = "PF00072"

# ╔═╡ 1462d06a-5b71-4b88-8021-772f6a99d0ac
step_type = :glauber

# ╔═╡ 4cc0056a-1c44-462c-bd37-7151488de809
profile = let
	profile = CP.load_model(; family=(fam, "profile"))
	PottsEvolver.set_gauge!(profile)
end

# ╔═╡ 09d5314b-1385-4af5-8513-359428009f5d
@subset(data, :step_type .== ^(:gibbs)).Δt_inf

# ╔═╡ Cell order:
# ╠═6d31e8ec-c765-426c-be50-e0c3c8a81a69
# ╠═4741ea54-53ca-4390-aec8-d09a8a0406bd
# ╠═488dc21f-8e4f-4c88-a49e-12b9d1880dc4
# ╠═4306b7f3-9600-4d89-93a7-37e5f56b537a
# ╠═5b24ca39-efb0-44b6-bbc5-bce43a18e8f7
# ╠═20fc2b1e-e589-4081-953a-77290f0e1aa9
# ╠═a5b8ef4e-1a96-4326-9d11-6ca9866e9bb3
# ╠═f7f3a237-737c-43fc-ba1e-e80aa33d927f
# ╟─60a8eeac-3f7c-4631-98b7-8c652f4913e4
# ╠═b24e065c-b478-469e-a587-99c89e47fba6
# ╠═e000a886-d58a-4ca0-86b9-6f1800dc73fe
# ╠═1462d06a-5b71-4b88-8021-772f6a99d0ac
# ╠═4cc0056a-1c44-462c-bd37-7151488de809
# ╠═09d5314b-1385-4af5-8513-359428009f5d

### A Pluto.jl notebook ###
# v0.20.5

using Markdown
using InteractiveUtils

# ╔═╡ 45c93084-1d76-4a85-bd6c-23b96ccc69f7
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ d8b076ad-ce2a-4f56-b2a0-fb34ebff7eb2
begin
	using BioSequenceMappings
	using DataFrames, DataFramesMeta
	using JLD2
	using PottsEvolver
	using ContinuousPotts
	using StatsPlots
	using StatsBase
end

# ╔═╡ 557aeeb1-85f6-426b-ac2c-1d35f3faac8e
begin
	include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))
	Plots.default(; pubfig(18)...)
end

# ╔═╡ a6a07e0a-987d-4525-83ac-590d04576152
folder = let
	f = readdir(
		datadir("simulated/phylogeny/distance_matrix_star_tree/PF00072");
		join=true,
	)
	@info joinpath(splitpath(first(f))[end-3:end])
	last(f)
end

# ╔═╡ 8c39f079-b91f-44ac-9b92-77bbf80f1802
family = "PF00072"

# ╔═╡ 0dfa22f5-b213-4560-8750-9ed7b852bb02
potts = CP.load_model(family=(family, "potts"));

# ╔═╡ 3fbc0fec-b254-4783-b500-e2f2f0e1b391
@load joinpath(folder, "data.jld2") data dmat_real

# ╔═╡ 7520726b-2484-4795-93d3-95de3b85c1cb
dbins, dvals = let
	# real distance values
	d = sort(unique(round.(dmat_real; sigdigits=5)))
	# edges around them
	x = zeros(length(d)+1)
	x[2:end-1] .= (d[2:end] + d[1:end-1])/2
	x[1] = d[1]-(d[2]-d[1])/2
	x[end] = d[end] + (d[end]-d[end-1])/2
	
	x, d
end

# ╔═╡ 32173c34-9bf8-4bf2-a95b-d89d748f8495
evolvers = sort(unique(data.evolver))[[1,3,2]]

# ╔═╡ 9e601dd8-456e-426f-93f1-c881e668ebb4
md"""
# Figures
"""

# ╔═╡ f63b6b1b-e3fb-4df4-bf33-a48ea8f06c8e
gdf = groupby(data, :root);

# ╔═╡ f8e2634a-e85f-4aee-904a-94131249f0e6
plts_bionj = map(collect(gdf)) do df
	p = plot()
	Rinit = df.Rinit[1]

	p_bionj = plot()
	for evolver in evolvers
		row = @subset df :evolver .== evolver
		_, y_av, y_std, n = CP.hist_smooth(dmat_real, row.dmat_bionj[1], dbins)
		plot!(dvals, y_av, label=evolver)
	end
	plot!([0,1], [0,1], line=(:black, :dash), label="")
	plot!(
		xlabel="Real distance",
		ylabel="Inferred distance",
		title="BIONJ - R=$(round(Rinit; sigdigits=3))",
	)
end

# ╔═╡ c8df9245-c1f9-489f-af82-dff312dec46b
plot(
	plts_bionj...; layout=grid(5,1), size=(600, 3000)
)

# ╔═╡ 84769190-f102-4b3b-ad26-d16b0d2ecdb3
let p = plot()
	# xvals, w = CP.histogram(data.dmat_bionj[1], dbins, dvals)
	# plot(xvals, w)
	scatter!(dmat_real, data.dmat_bionj[1])
	_, yav, ystd, nvals = CP.hist_smooth(
		dmat_real, data.dmat_bionj[1], dbins; 
	)
	plot!(dvals, yav, marker=:o)
end

# ╔═╡ e31bc4bc-23c2-4581-98be-ee9f9081f340
dbins

# ╔═╡ b814c605-70bd-46a8-9e7f-79420aa8b705
md"""
# Utils
"""

# ╔═╡ 62f59f30-75e7-4713-b582-2f5bb1522be1
function total_transition_rate(sequence, potts, step_type=:glauber)
	return sum(PottsEvolver.transition_rates(sequence, potts, step_type))
end

# ╔═╡ 59e1a95a-91ef-4f95-a6c0-61f972bfd068
@transform!(data, @byrow :Rinit = total_transition_rate(:root, potts));

# ╔═╡ Cell order:
# ╠═45c93084-1d76-4a85-bd6c-23b96ccc69f7
# ╠═d8b076ad-ce2a-4f56-b2a0-fb34ebff7eb2
# ╠═557aeeb1-85f6-426b-ac2c-1d35f3faac8e
# ╠═a6a07e0a-987d-4525-83ac-590d04576152
# ╠═8c39f079-b91f-44ac-9b92-77bbf80f1802
# ╠═0dfa22f5-b213-4560-8750-9ed7b852bb02
# ╠═3fbc0fec-b254-4783-b500-e2f2f0e1b391
# ╠═59e1a95a-91ef-4f95-a6c0-61f972bfd068
# ╠═7520726b-2484-4795-93d3-95de3b85c1cb
# ╠═32173c34-9bf8-4bf2-a95b-d89d748f8495
# ╟─9e601dd8-456e-426f-93f1-c881e668ebb4
# ╠═f63b6b1b-e3fb-4df4-bf33-a48ea8f06c8e
# ╠═f8e2634a-e85f-4aee-904a-94131249f0e6
# ╠═c8df9245-c1f9-489f-af82-dff312dec46b
# ╠═84769190-f102-4b3b-ad26-d16b0d2ecdb3
# ╠═e31bc4bc-23c2-4581-98be-ee9f9081f340
# ╟─b814c605-70bd-46a8-9e7f-79420aa8b705
# ╠═62f59f30-75e7-4713-b582-2f5bb1522be1

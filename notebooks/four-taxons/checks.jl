### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ 203fb22a-6af7-11f1-03c1-f17a4f8622fb
begin
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 4a514f45-72ac-4dc7-8cdd-a320c2e1d7d3
begin
	using Chain
	using CSV
	using DataFrames, DataFramesMeta
	using FASTX
	using Glob
	using StatsBase
	using StatsPlots
	using TreeTools
end

# ╔═╡ c7c7f245-42ad-4a02-a183-849e65fdbaf6
sim_folder = datadir("simulated/four-taxon/default/simulations")

# ╔═╡ 7d1f1472-55e4-4537-a1a0-f40330b6577f
function retrieve_sequences()
	# files = glob([Regex("q$(q).*$(sim)"), r"fasta"], sim_folder)
	files = glob([r".*", r"fasta"], sim_folder)
	dat = []
	for file in files
		m = match(r"simulations/T=([0-9,\.]*)_init=q(\d*)_.*_simulator=(.*)/", file)
		isnothing(m) && (@warn "Problem with $file"; break)
		T = parse(Float64, m.captures[1])
		quantile = parse(Int, m.captures[2])
		simulator = m.captures[3]
		
		seqs = []
		FASTAReader(open(file, "r")) do reader
			for rec in reader
				if identifier(rec) == "A"
					push!(seqs, sequence(rec))
				elseif identifier(rec) == "D"
					push!(seqs, sequence(rec))
				end
			end
		end
		length(seqs) != 2 && (@warn "Problem with $file"; break)
		tup = (; T, quantile, simulator, A=seqs[1], D=seqs[2])
		push!(dat, tup)
	end

	return DataFrame(dat)
		
end

# ╔═╡ d4d8571b-af2a-49c0-a230-7c0c459a0884
function hamming(X, Y)
	h = 0
	for (x, y) in zip(X, Y)
		if x != y
			h += 1
		end
	end
	return h / length(X)
end

# ╔═╡ 6e2b45c5-cd8b-447c-8fd8-0775cff606a0
data = let
	dat = retrieve_sequences()
	@transform! dat @byrow :hamming = hamming(:A, :D)
end

# ╔═╡ 4e9daa16-e670-46ca-bb9c-998d60d5cbf6
data_averaged = let 
	df = @groupby data :T :quantile :simulator
	df = @combine df :av_hamming = mean(:hamming)
end

# ╔═╡ 0ce8e360-d09c-4a4b-b4a7-4457671ceaa9
qvals = data.quantile |> unique |> sort

# ╔═╡ f3239454-dad5-4cd5-ada5-78d891e0f3bc
simulators = data.simulator |> unique |> sort

# ╔═╡ 1317841d-a87d-44c8-a831-b81b5d9a5452
q_colors = let
	pal = palette(:bluesreds, length(qvals))
	Dict((q => pal[i]) for (i, q) in enumerate(qvals))
end

# ╔═╡ 00d5a24e-bf3c-420e-a634-3a2a35c34997
q_names = let
	n = ["slow", "intermediate", "fast"]
	Dict((q => n[i]) for (i, q) in enumerate(qvals))
end

# ╔═╡ 8ee6248d-dd3b-4862-a653-31fb43cb5670
plts_lin = map(simulators) do sim 
	p = plot()
	gdf = @chain data_averaged begin
		@subset :simulator .== sim
		@groupby :quantile
	end
	for df in gdf
		q = df.quantile[1]
		@df df scatter!(2*:T, :av_hamming, label=q_names[q], color=q_colors[q])
	end
	plot!([1e-3, 1], [1e-3, 1], label="", line=(:black, :dash))
	plot!(
		ylim=(-0.025, 1.025),
		xlim=(1e-3, 0.5),
		title=sim,
		legend=:outerright,
		xlabel="time"
	)
end

# ╔═╡ b2868d0b-7050-4322-b643-0b3712b8f434
md"""
Check: hamming distance initially increases as $h = t$. 
"""

# ╔═╡ fd8f07da-2fbb-4b6e-a985-17528cacba04
plot(
	plts_lin...; 
	layout=grid(3, 1), size=(600, 600),
)

# ╔═╡ 5ba99f11-bf11-498a-9e77-db71bb8a2cde
plts_log = map(simulators) do sim 
	p = plot()
	gdf = @chain data_averaged begin
		@subset :simulator .== sim
		@groupby :quantile
	end
	for df in gdf
		q = df.quantile[1]
		@df df scatter!(2*:T, :av_hamming, label=q_names[q], color=q_colors[q])
	end
	plot!(
		xscale=:log10,
		ylim=(-0.025, 1.025),
		title=sim,
		legend=:outerright,
		xlabel="time",
	)
end

# ╔═╡ 06c90ea0-5a00-46fa-bbe8-e03c55428e10
plot(
	plts_log...; 
	layout=grid(3, 1), size=(600, 600),
)

# ╔═╡ Cell order:
# ╠═203fb22a-6af7-11f1-03c1-f17a4f8622fb
# ╠═4a514f45-72ac-4dc7-8cdd-a320c2e1d7d3
# ╠═c7c7f245-42ad-4a02-a183-849e65fdbaf6
# ╠═7d1f1472-55e4-4537-a1a0-f40330b6577f
# ╟─d4d8571b-af2a-49c0-a230-7c0c459a0884
# ╠═6e2b45c5-cd8b-447c-8fd8-0775cff606a0
# ╠═4e9daa16-e670-46ca-bb9c-998d60d5cbf6
# ╠═0ce8e360-d09c-4a4b-b4a7-4457671ceaa9
# ╠═f3239454-dad5-4cd5-ada5-78d891e0f3bc
# ╠═1317841d-a87d-44c8-a831-b81b5d9a5452
# ╠═00d5a24e-bf3c-420e-a634-3a2a35c34997
# ╠═8ee6248d-dd3b-4862-a653-31fb43cb5670
# ╟─b2868d0b-7050-4322-b643-0b3712b8f434
# ╠═fd8f07da-2fbb-4b6e-a985-17528cacba04
# ╠═5ba99f11-bf11-498a-9e77-db71bb8a2cde
# ╠═06c90ea0-5a00-46fa-bbe8-e03c55428e10

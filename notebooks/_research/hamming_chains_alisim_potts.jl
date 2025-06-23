### A Pluto.jl notebook ###
# v0.20.5

using Markdown
using InteractiveUtils

# ╔═╡ 98c0a4e4-08c6-11f0-21b2-e9ed4ce1130b
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ b535d4ad-3ed9-4017-8d63-ea9093865799
begin
	using BioSequenceMappings
	using DataFrames, DataFramesMeta
	using PottsEvolver
	using ContinuousPotts
	using StatsPlots
	using StatsBase
end

# ╔═╡ 9a81f91c-5370-4253-8e7f-c841e2db05c1
begin
	include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))
	Plots.default(; pubfig(18)...)
end

# ╔═╡ 426faecc-f9cd-444e-a1b3-7f714f73b215
data = wload(datadir(
	"simulated/phylogeny/chains/alisim_potts/PF00072/results.jld2"
));

# ╔═╡ ce417717-3c44-47d9-90cd-ac6c4d41abd9
model_keys = sort(filter(!=("initial_sequences"), collect(keys(data))); rev=true)

# ╔═╡ f27577cf-4111-4077-b543-e2740e635664
potts = CP.load_model(; family=("PF00072", "potts"));

# ╔═╡ 15df169c-ccf4-4917-9daa-d36c9c1b11be
md"""
# Hamming from init
"""

# ╔═╡ 83aca994-8352-4b77-a061-3a3e3a1f6065
md"""
# Energy

Unsurprisingly, it's terrible for the LG model. 
The bad performance even at very small times is because alisim removes gaps even from the starting sequence. At $t=0.3$ the energy is already much higher than anything from the Potts model. 
"""

# ╔═╡ 0bfffe55-2dca-4be6-9f78-05778f48674b
md"""
# Hamming to init vs R
"""

# ╔═╡ f1f6c4f6-1563-499e-a186-0c931c6e94e2
md"""
`data_by_init["model"]`: Dict of dataframes, with keys corresponding to initial sequences
"""

# ╔═╡ 5bec8b66-1e34-47df-8b46-00dcbb4d5409
data_by_init = let
	mk = first(model_keys)
	data_by_init = Dict()
	for mk in model_keys
		data_by_init[mk] = Dict()
		for s0 in data["initial_sequences"]
			# select all columns matching s0 (+ the tvals col)
			function matches_s0(col)
				if col[1] isa AbstractFloat
					return true
				elseif hamming(col[1], s0; exclude_state=aa_alphabet('-')) == 0
					return true
				end
				return false
			end
			
			data_by_init[mk][s0] = select(data[mk], matches_s0.(eachcol(data[mk])))
		end
	end
	data_by_init
end;

# ╔═╡ 75d1a746-8498-45ad-b203-0840dc5f1bc9
init_by_R = let
	R(x) = sum(PottsEvolver.transition_rates(x, potts, :glauber))
	sort(data["initial_sequences"]; by=R)
end

# ╔═╡ c02a3101-fc93-4453-aaff-b222d167480e
md"""
# Utils
"""

# ╔═╡ 2de62562-3768-4ba5-af1a-c75391ae3f6f
function av_hamming_init(df::DataFrame)
	cols = filter(!=(:tvals), propertynames(df))
	return map(eachrow(df)) do r
		mean(c -> hamming(r[c], df[1, c]), cols)
	end
end

# ╔═╡ e7cfede3-2049-465c-9624-a0d0bdec06d5
let p = plot()
	for k in model_keys
		df = data[k]
		tvals = df.tvals
		av_h = av_hamming_init(df)
		plot!(p, tvals[2:end], av_h[2:end], label=k, line=(4))
	end
	plot!(
		xticks=logrange(1e-2, 10, length=4),
		xscale=:log10,
	)
end

# ╔═╡ 91658735-baba-47b8-b1c2-fa658f658c60
hamming_init_vs_R = map(enumerate(init_by_R)) do (i, s0)
	# s0 = first(data["initial_sequences"])
	R = sum(PottsEvolver.transition_rates(s0, potts, :glauber))
	R = round(R; sigdigits=4)

	p = plot()
	for k in model_keys
		df = data_by_init[k][s0]
		tvals = df.tvals
		av_h = av_hamming_init(df)
		plot!(p, tvals[2:end], av_h[2:end], label=k, line=(4))
	end
	plot!(
		xticks=logrange(1e-2, 10, length=4),
		xscale=:log10,
		title="R=$R", 
		# legend=(i == length(init_by_R)) ? :outerright : false,
		legend=false,
	)
end

# ╔═╡ c2c4a9ae-bcc8-4673-b65b-5c95ffc797af
plot(
	hamming_init_vs_R...;
	layout=grid(3,4), size=(2000, 1500),
	# legend=true,
)

# ╔═╡ 94afbcf8-2968-4c29-a8de-9bfc22cfecd5
function av_energy(df::DataFrame)
	cols = filter(!=(:tvals), propertynames(data[first(model_keys)]))
	return map(eachrow(df)) do r
		mean(c -> energy(r[c], potts), cols)
	end
end

# ╔═╡ ff93906f-5658-4042-8eff-7359339935a8
let p = plot()
	for k in model_keys
		df = data[k]
		tvals = df.tvals
		av_E = av_energy(df)
		plot!(p, tvals[2:end], av_E[2:end], label=k, line=(4))
	end
	plot!(
		xticks=logrange(1e-2, 10, length=4),
		xscale=:log10,
		legend=:topleft,
	)
end

# ╔═╡ Cell order:
# ╠═98c0a4e4-08c6-11f0-21b2-e9ed4ce1130b
# ╠═b535d4ad-3ed9-4017-8d63-ea9093865799
# ╠═9a81f91c-5370-4253-8e7f-c841e2db05c1
# ╠═426faecc-f9cd-444e-a1b3-7f714f73b215
# ╠═ce417717-3c44-47d9-90cd-ac6c4d41abd9
# ╠═f27577cf-4111-4077-b543-e2740e635664
# ╟─15df169c-ccf4-4917-9daa-d36c9c1b11be
# ╟─e7cfede3-2049-465c-9624-a0d0bdec06d5
# ╟─83aca994-8352-4b77-a061-3a3e3a1f6065
# ╟─ff93906f-5658-4042-8eff-7359339935a8
# ╟─0bfffe55-2dca-4be6-9f78-05778f48674b
# ╟─f1f6c4f6-1563-499e-a186-0c931c6e94e2
# ╠═5bec8b66-1e34-47df-8b46-00dcbb4d5409
# ╠═91658735-baba-47b8-b1c2-fa658f658c60
# ╟─c2c4a9ae-bcc8-4673-b65b-5c95ffc797af
# ╠═75d1a746-8498-45ad-b203-0840dc5f1bc9
# ╟─c02a3101-fc93-4453-aaff-b222d167480e
# ╠═2de62562-3768-4ba5-af1a-c75391ae3f6f
# ╠═94afbcf8-2968-4c29-a8de-9bfc22cfecd5

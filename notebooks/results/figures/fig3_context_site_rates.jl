### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ 0f1588f5-8ce8-4196-9d2b-bad37096323a
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 3bc2e7bb-80b1-40ff-8cff-2e6b07f33de3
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

# ╔═╡ d3bcdf25-dc88-45ad-99c6-f0e2f4ee4c8d
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 9478c6ca-a3bf-4417-a4f0-ebb8d627dc45
mm = Plots.PlotMeasures.mm

# ╔═╡ ff410deb-508c-4c17-bbe8-36b18d36803c
Plots.default(; pubfig(18)...)

# ╔═╡ 3c035b97-4fcc-47a0-a668-b0f6207da84d
function load_data(family, step_type)
	return wload(datadir("figures/fig3", "$(family)_$(step_type).jld2"))
end

# ╔═╡ cf329b0e-d836-4343-b48e-f539a060d078
"""
	covariance_heatmap(Rmat, site_ranking=nothing; kwargs...)
"""
function covariance_heatmap(Rmat, site_ranking=nothing; kwargs...)
	site_ranking = isnothing(site_ranking) ? (1:size(Rmat, 1)) : site_ranking
	# covariance matrix
	C = let 
		X = Rmat .- mean(Rmat, dims=2) # remove mean over seqs
		X = X[site_ranking, :]
		X*X' / size(X, 2) # LxL matrix
	end

	## remove diag in heatmap
	# C = convert(Matrix{Union{Missing, Float64}}, C)
	# foreach(i -> C[i,i]=missing, 1:L)
	
	Cmax = maximum(skipmissing(C))
	p = heatmap(C, clim=(-Cmax, Cmax), color=:bluesreds)
	plot!(;
		  kwargs...
	 )
end

# ╔═╡ e3d29fdc-b000-4a3b-90c9-f077689bc30e
"""
	scatter_Rc_var_v_av(data; marker_args=(strokewidth=1, markeralpha=.85))
"""
function scatter_Rc_var_v_av(
	data; 
	marker_args=(markerstrokewidth=.25, markeralpha=.85)
)
	@unpack R_mat, chunks = data
	Ri_av = mean(R_mat, dims=2)
	Ri_var = var(R_mat, dims=2)

	p = plot()
	for (i, (label, chunk)) in enumerate(chunks)
		scatter!(
			Ri_av[chunk], Ri_var[chunk];
			label="Chunk $i: $label", marker_args...
		)
	end
	plot!(
		xlabel=L"\left\langle R_i^C \right\rangle",
		ylabel=L"Var(R_i^C)",
		labelfontsize=20,
		yticks=0:.25:maximum(Ri_var),
		xticks=0:0.5:maximum(Ri_av),
		legend=:outertop,
		bottom_margin=15mm,
		# ylim=(-0.01, maximum(Ri_var)*1.1)
	)
	return p
end

# ╔═╡ 8696655d-8447-42e2-9209-32205ecf6371
"""
	histograms_Ri_chunk(data_figure)
"""
function histograms_Ri_chunk(data_figure; kwargs...)
	@unpack R_mat, chunks = data_figure
	bins = range(extrema(R_mat)..., length=25)
	
	xticks_vals = collect(0:.5:maximum(bins))
	
	plts = map(enumerate(chunks)) do (i, (label, chunk))
		# distribution of the average R (over sites) for this chunk
		Ri_chunk = vec(mean(R_mat[chunk, :], dims=1))
		p = histogram(
			Ri_chunk; 
			bins, color=i, label="",
		)
		vline!([mean(Ri_chunk)], label="", line=(:black, :dash))
		yl, ym = ylims(p) # to increase ylim by a bit
		plot!(;
			xlim=(-0.025, maximum(R_mat)*0.8),
			xticks=(xticks_vals, ["" for _ in 1:length(xticks_vals)]),
		    ylims=(yl, 1.2*ym),
			yticks=round.(range(yl, 1.2*ym, length=4); sigdigits=1),  
			bottom_margin=-7mm,
			kwargs...
		)
	end

	p = plts[1] # add title 
	plot!(p, title="Distribution over nat. sequences")
	plot!(p, topmargin=0mm)
	
	p = plts[end] # add x-label and ticks for this one
	plot!(p; 
		xlabel=L"Average $R_i^C$ in chunk",
		xticks=xticks_vals,
		bottom_margin=10mm,
	)

	return plts
end

# ╔═╡ ecab0196-8cec-4849-a4a5-2a2b93510e9d
"""
	hamming_vs_time(data_figure)
"""
function hamming_vs_time(data)
	@unpack data_hvt = data
	plts = []
	gdf = groupby(sort(data_hvt, :Rinit_av), :chunk_label)
	Rlabels = ["slow contexts", "intermediate", "fast contexts"]
	L = Int(sum(length, data_hvt.chunk)/3) # tricky ... 
	
	for (k, (grp, df)) in enumerate(pairs(gdf))
		chunk_label = grp.chunk_label
		p = plot()
		for (i, r) in enumerate(eachrow(df))
			plot!(
				r.tvals, r.mean_hamming_init;
				line_z=round(r.Rinit_av/L, sigdigits=2), 
				seriescolor=:bluesreds, 
				colorbar=false, 
				# label="$(Rlabels[i])",
				label="$(Rlabels[i]) - <R>=$(round(r.Rinit_av/L, sigdigits=2))",
			)
		end
		
		xticks = (k == length(gdf)) ? (0:5:20) : (0:5:20, ["" for _ in 0:5:20])
		legend = (k == length(gdf)) ? (:bottomright) : false
		xlabel = (k == length(gdf)) ? "time" : ""
		bottom_margin = (k == length(gdf)) ? 10mm : -5mm
		plot!(; 
			xlabel,
			ylabel="Hamming distance", 
			xticks,
			yticks=0:.2:1,
			ylim=(-0.025, 1.025),
			legend,
			bottom_margin,
			legendfontsize=16,
		 )
		Plots.annotate!(
			(10, 0.95, (chunk_label * " sites", 18))
		)
		push!(plts, p)
	end
	return plts
end

# ╔═╡ 64830935-8cd3-4616-baf6-b3f435a8cd72
function letter_label!(p, letter, position=(.05, .93))
	annotate!(
		p, 
		[(position, Plots.text(letter, :left, 26, :black, "Helvetica Bold"))]
	)
end

# ╔═╡ 9fcbb543-076d-485e-9a74-02fcad1a996d
function interesting_positions(L; family="PF00072")
	# one site that should be very context dependent
	# another that should be context independent
	# interpreted as indices in a ranking of sites
	return if family == "PF00072"
		1, round(Int, 2*L/3) + 1
	else
		1, round(Int, 2*L/3)
	end
end

# ╔═╡ df9fb994-db3c-49bb-8565-3f8ca42ba2c9
"""
	scatter_Rc_contexts(
		data_figure; marker_args=(strokewidth=1, markeralpha=.75),
	)
"""
function scatter_Rc_contexts(
	data_figure; marker_args=(markerstrokewidth=.25, markeralpha=.75),
)
	# plotting the first init vs the last
	@unpack Ri_inits, initial_sequences, site_ranking = data_figure
	# sort inits - it's an array of tuples (sequence, R)
	initial_sequences = sort(initial_sequences, by=x->x[2])
	Ri_slow = Ri_inits[initial_sequences[1][1]]
	Ri_fast = Ri_inits[initial_sequences[3][1]]
	
	p = scatter(
		Ri_slow, Ri_fast; label="", marker_args...
	)

	# Plot "special" positions that will be shown as histograms below
	i, j = interesting_positions(length(site_ranking))
	i, j = site_ranking[[i, j]]
	scatter!(
		Ri_slow[i:i], Ri_fast[i:i]; 
		label="i=$i", color=:red, marker=(:^, 16), markerstrokewidth=.75,
	)
	scatter!(
		Ri_slow[j:j], Ri_fast[j:j]; 
		label="i=$j", color=:green, marker=(:^, 16), markerstrokewidth=.75,
	)

	# Diagonal line
	plot!(
		[extrema(Ri_fast)...], [extrema(Ri_fast)...]; 
		line=(:black, :dash), label=""
	)
	plot!(
		xlabel=L"$R_i^{C}$ - slow context", 
		ylabel=L"$R_i^{C}$ - fast context",
		labelfontsize=20,
		bottom_margin=15mm,
	)
	
	return p
end

# ╔═╡ 3beedbf8-c1f7-4b76-a080-d0441a44b20a
"""
	histograms_Ri_special_positions(data_figure)
"""
function histograms_Ri_special_positions(data_figure)
	@unpack R_mat, site_ranking = data_figure

	# get the two positions to plot
	i, j = interesting_positions(length(site_ranking))
	i, j = site_ranking[[i, j]]

	# what to plot, and bins
	Ri = vec(R_mat[i, :])
	Rj = vec(R_mat[j, :])
	bins = range(extrema(vcat(Ri, Rj))..., length=20)
	xticks_vals = collect(0:.5:maximum(bins))

	# plot
	lw = 2 # bar stroke width
	pi = histogram(
		Ri; 
		bins, 
		label=" i=$i", 
		color=:red, 
		lw,
		xticks=(xticks_vals, ["" for _ in 1:length(Ri)]),
		title="Distribution over nat. sequences",
		top_margin=0mm,
		bottom_margin=-7mm,
	)
	pj = histogram(
		Rj; 
		bins, 
		label=" i=$j", 
		color=:green, 
		lw,
		xticks=xticks_vals, 
		xlabel=L"R_i^C",
		bottom_margin=10mm,
	)

	return pi, pj
end

# ╔═╡ cc9f7f64-47fb-402e-a15e-49c263fd932f
begin
	function make_figure3(data_figure)
		p1 = scatter_Rc_contexts(data_figure)
	
		# 
		@unpack R_mat, site_ranking = data_figure
		xticks=nothing
		yticks=nothing
		hm1 = covariance_heatmap(R_mat; colorbar=false, xticks, yticks)
		hm2 = covariance_heatmap(R_mat, site_ranking; colorbar=false, xticks, yticks)
	
		pi, pj = histograms_Ri_special_positions(data_figure)
	
		p2 = scatter_Rc_var_v_av(data_figure)
		h1, h2, h3 = histograms_Ri_chunk(
			data_figure; 
			# yticks=(0:100:1000, ["" for _ in 0:100:1000])
		)
	
		ht1, ht2, ht3 = hamming_vs_time(data_figure)

		# label plots with letters
		letter_label!(p1, "A", (1.05, .95))
		letter_label!(pi, "B", (1.05, .95))
		letter_label!(p2, "C", (0.05, .88))
		letter_label!(h1, "D", (0.05, .78))
		letter_label!(ht1, "E", (.88, .10))

		# standardize x-axis in some plots
		lim_Ric = xlims(p1)
		foreach(p -> xlims!(p, lim_Ric), (pi, pj))
		lim_av_Ric = xlims(p2)
		foreach(p -> xlims!(p, lim_av_Ric), (h1, h2, h3))
		
		layout = @layout(
			[
				[p1{0.55h}; _; pi{0.21h} ; pj{0.21h}] [p2{0.5h}; h1; h2; h3] [ht1; ht2; ht3]
			]
		)
		plot(
			p1, pi, pj, p2, h1, h2, h3, ht1, ht2, ht3; 
			layout,
			size=(1800, 1000),
			left_margin=15mm,
			gridalpha=.05,
			dpi=250,
		)
	end
	function make_figure3(family, step_type)
		data_figure = load_data(family, step_type)
		return make_figure3(data_figure)
	end
end

# ╔═╡ 63f40757-09c8-4fcf-8c8a-19113f40d703
let 
	fig3 = make_figure3("PF00072", :glauber)
	plot!(fig3, gridalpha=0.1)
	savefig(
		fig3, plotsdir("article/main_text/figure3.pdf")
	)
	fig3
end

# ╔═╡ 1e4234fd-87c5-42bc-817b-d0a87d51f0df
for step_type in [:metropolis, :sqrt, :gibbs]
	fig3 = make_figure3("PF00072", step_type)
	plot!(fig3, gridalpha=0.1)
	savefig(
		fig3, plotsdir("article/SI/figure3_PF00072_$(step_type).pdf")
	)
end

# ╔═╡ 1a86a678-a0f9-43c1-8f53-61e73fd17571
for family in ["PF00595", "PF13354"]
	fig3 = make_figure3(family, :glauber)
	plot!(fig3, gridalpha=0.1)
	savefig(
		fig3, plotsdir("article/SI/figure3_$(family).pdf")
	)
end

# ╔═╡ fa1564d8-d91c-4d2b-b9cb-6bb386e6ddce
fig3 = make_figure3("PF00072", :glauber)

# ╔═╡ Cell order:
# ╠═0f1588f5-8ce8-4196-9d2b-bad37096323a
# ╠═3bc2e7bb-80b1-40ff-8cff-2e6b07f33de3
# ╠═d3bcdf25-dc88-45ad-99c6-f0e2f4ee4c8d
# ╠═9478c6ca-a3bf-4417-a4f0-ebb8d627dc45
# ╠═ff410deb-508c-4c17-bbe8-36b18d36803c
# ╠═3c035b97-4fcc-47a0-a668-b0f6207da84d
# ╠═df9fb994-db3c-49bb-8565-3f8ca42ba2c9
# ╠═3beedbf8-c1f7-4b76-a080-d0441a44b20a
# ╠═cf329b0e-d836-4343-b48e-f539a060d078
# ╠═e3d29fdc-b000-4a3b-90c9-f077689bc30e
# ╠═8696655d-8447-42e2-9209-32205ecf6371
# ╠═ecab0196-8cec-4849-a4a5-2a2b93510e9d
# ╠═64830935-8cd3-4616-baf6-b3f435a8cd72
# ╠═cc9f7f64-47fb-402e-a15e-49c263fd932f
# ╠═63f40757-09c8-4fcf-8c8a-19113f40d703
# ╠═1e4234fd-87c5-42bc-817b-d0a87d51f0df
# ╠═1a86a678-a0f9-43c1-8f53-61e73fd17571
# ╠═9fcbb543-076d-485e-9a74-02fcad1a996d
# ╠═fa1564d8-d91c-4d2b-b9cb-6bb386e6ddce

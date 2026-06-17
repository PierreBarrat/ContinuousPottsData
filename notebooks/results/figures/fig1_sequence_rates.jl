### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ edb0a9d3-d34d-41d0-af44-933dff29d50d
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__)
end

# ╔═╡ cc52e329-948c-48d9-b5c9-92255e9e67f1
begin
	using LaTeXStrings
	using StatsPlots
end

# ╔═╡ 61eabc6c-e4b1-4638-947a-0edc7a7c15d0
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 513f0fb7-3b5b-4136-ba48-c06007850ae5
begin
	include("fig1_notebooks/Rseq_distribution.jl")
	include("fig1_notebooks/hamming_to_init.jl")
end

# ╔═╡ 96ecbfa7-9a5c-40c0-a5f8-ca52497f1e5d
mm = Plots.PlotMeasures.mm

# ╔═╡ eb1c9f47-4813-4ba6-87c7-2edac6c11b1c
Plots.default(; pubfig(18)...)

# ╔═╡ 5098865e-a6dd-4dad-a376-27d846097c62
function letter_label!(p, letter)
	annotate!(
		p, 
		[((.05, .93), Plots.text(letter, :left, 26, :black, "Helvetica Bold"))]
	)
end

# ╔═╡ c1e76bcb-65cd-43a6-8038-2dae8c7f135a
# for use in REPL
function do_fig1(family, step_type; marker_args=(markersize=4, markeralpha=.5))
	(
		plt_R_potts_v_profile,
		plt_R_distribution,
		plt_R_vs_E,
		plt_R_vs_CDE,
	) = make_sequence_rates_plots(family, step_type; marker_args)
	(
		plt_hamming_v_time,
		_,
		plt_hamming_v_time_by_init
	) = make_hamming_v_time_plots(
		   datadir("simulated/chains", family, "data_summarized.jld2");
		   step_type
	)
	
	# annotate and place legend
	letter_label!(plt_R_distribution, "A")
	plot!(plt_R_potts_v_profile, legend=:bottomright)
	letter_label!(plt_R_potts_v_profile, "B")
	letter_label!(plt_R_vs_E, "C")
	letter_label!(plt_hamming_v_time, "D")
	letter_label!(plt_hamming_v_time_by_init, "E")

	# standardize limits for R/L axes
	lim_potts = xlims(plt_R_potts_v_profile)
	xlims!(plt_R_distribution, lim_potts)
	xlims!(plt_R_vs_E, lim_potts)
	xlims!(plt_R_vs_CDE, lim_potts)
	
	# layout = @layout([a{.55h} [b; c]; d e])
	layout = @layout([a b c; d{.45w} e])
	p = plot(
		plt_R_distribution, 
		plt_R_potts_v_profile,
		plt_R_vs_E,
		plt_hamming_v_time,
		plt_hamming_v_time_by_init;
		layout,
		size=(1.8*1000, 1000),
		left_margin=10mm,
		bottom_margin=10mm,
		dpi=250, 
		gridalpha=.10,   
	)
end

# ╔═╡ bc6106ed-7e0d-4ce9-8669-09fd43265966
do_fig1("PF00072", :glauber)

# ╔═╡ 7db7a365-bb4b-4bda-8638-199d85fa862f
function do_main_fig1()
	family = "PF00072"
	step_type = :glauber
	fig1 = do_fig1(family, step_type)
	savefig(fig1, projectdir("plots/article/main_text", "figure1.pdf"))
	return fig1
end

# ╔═╡ 119abb89-6955-4888-9220-9046ba882fcf
function do_all_fig1()
	marker_args=(markersize=5, markeralpha=.6, markerstrokewidth=.5)
	
	families = ["PF00072", "PF00595", "PF13354"]
	step_types = [:gibbs, :glauber, :sqrt, :metropolis]
	
	main_fam = "PF00072"
	main_step_type = :glauber
	
	@info "# Figure one for all families"
	for family in families
		@info family
		step_type = main_step_type
		fig1 = do_fig1(family, step_type; marker_args)

		save_file = if family == main_fam
			projectdir("plots/article/main_text", "figure1.pdf")
		else
			projectdir("plots/article/SI", "figure1_$(family).pdf")
		end
		savefig(fig1, save_file)

		# plt_R_vs_CDE never actually defined, needs fix
		# if family == main_fam
		# 	# CDE vs rate plot for SI
		# 	p = plot!(
		# 		plt_R_vs_CDE;
		# 		left_margin=10mm,
		# 		bottom_margin=10mm,
		# 		size=(600, 600),
		# 		dpi=250,
		# 	)
		# 	savefig(p, projectdir("plots/article/SI", "CDE_v_R_$(main_fam).pdf"))
		# end
	end

	@info "# Figure 1 for all step types"
	for step_type in step_types
		@info "step_type"
		step_type == main_step_type && continue # already done
		family = main_fam
		fig1 = do_fig1(family, step_type; marker_args)
		savefig(
			fig1, 
			projectdir("plots/article/SI", "figure1_$(family)_$(step_type).pdf")
		)
	end
end

# ╔═╡ e05170e7-5dc1-404a-af2f-d7beb473a98b
do_all_fig1()

# ╔═╡ 571f44a9-c518-482d-98ba-eb30c45543bf
# ╠═╡ disabled = true
#=╠═╡
if family == "PF00072"
	savefig(
		fig1, projectdir("plots/article/main_text", "figure1.pdf")
	)

	# CDE plot for SI
	p = plot!(
		plt_R_vs_CDE;
		left_margin=10mm,
		bottom_margin=10mm,
		size=(600, 600),
		dpi=250,
	)
	savefig(p, projectdir("plots/article/SI", "CDE_v_R_PF00072.pdf"))
end
  ╠═╡ =#

# ╔═╡ Cell order:
# ╠═edb0a9d3-d34d-41d0-af44-933dff29d50d
# ╠═cc52e329-948c-48d9-b5c9-92255e9e67f1
# ╠═61eabc6c-e4b1-4638-947a-0edc7a7c15d0
# ╠═96ecbfa7-9a5c-40c0-a5f8-ca52497f1e5d
# ╠═eb1c9f47-4813-4ba6-87c7-2edac6c11b1c
# ╠═513f0fb7-3b5b-4136-ba48-c06007850ae5
# ╠═5098865e-a6dd-4dad-a376-27d846097c62
# ╠═c1e76bcb-65cd-43a6-8038-2dae8c7f135a
# ╠═bc6106ed-7e0d-4ce9-8669-09fd43265966
# ╠═7db7a365-bb4b-4bda-8638-199d85fa862f
# ╠═119abb89-6955-4888-9220-9046ba882fcf
# ╠═e05170e7-5dc1-404a-af2f-d7beb473a98b
# ╠═571f44a9-c518-482d-98ba-eb30c45543bf

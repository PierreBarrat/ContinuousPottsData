### A Pluto.jl notebook ###
# v0.20.16

using Markdown
using InteractiveUtils

# ╔═╡ c5782337-691c-45b6-bc6e-ff738530f73c
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__)
end

# ╔═╡ e508f164-4661-4410-b7c2-d312296495df
begin
	using BioSequenceMappings
	using DataFrames
	using DataFramesMeta
	using Distributions
	using EasyFit
	using LaTeXStrings
	using Logging, LoggingExtras
	using PottsEvolver
	using ContinuousPotts
	using PlutoUI
	using StatsBase
	using StatsPlots
end

# ╔═╡ b16bb0fd-adbe-417f-b2d1-28a9010cbb00
"""
	get_models_and_omega(family, step_type)

Return a named tuple with fields: `potts`, `profile`, `Ω_potts_sample`, `Ω_potts_nat`, and so on ...
"""
function get_models_and_omega(family, step_type)
	potts = CP.load_model(family=(family, "potts"))
	profile = CP.load_model(family=(family, "profile"))

	D = CP.ref_families[family]
	Ω_potts_sample = D["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
	Ω_potts_nat = D["potts"]["av_sub_rate_nat"]["aa"][string(step_type)]
	Ω_profile_sample = D["profile"]["av_sub_rate_model"]["aa"][string(step_type)]
	Ω_profile_nat = D["profile"]["av_sub_rate_nat"]["aa"][string(step_type)]

	return (;
		potts, profile,
		Ω_potts_sample, Ω_potts_nat,
		Ω_profile_sample, Ω_profile_nat
   )
end

# ╔═╡ b28a218b-099d-43e8-b5b0-05d50c36be85
"""
	get_natural_sequences(family, M)
"""
function get_natural_sequences(family, M)
	aln = read_fasta(projectdir(CP.ref_families[family]["alignment"]))
	aln = BioSequenceMappings.subsample_random(aln, M)
	return map(AASequence, aln)
end

# ╔═╡ e9e703d7-40df-4d48-a7fd-46bc491ab1a2
"""
	get_eq_sample(model, step_type, Ω, M)

Return a vector of `AASequence`
"""
function get_eq_sample(model, step_type, Ω, M)
	params = SamplingParameters(;
		sampling_type=:continuous,
		step_type,
		Teq=50,
		burnin=250,
		substitution_rate=Ω,
	)
	mcmc_sample(
		model, M, params; 
		init=:random_aa, progress_meter=false, alignment_output=false,
	).sequences
end

# ╔═╡ 04a9d0b1-2dcc-4887-9e9d-e7501b5072c3
"""
	compute_R_values(sequences, model, step_type, Ω)
"""
function compute_R_values(sequences, model, step_type, Ω)
	(; L) = size(model)
	return map(sequences) do s
		CP.unscaled_total_substitution_rate(s, model, step_type) / Ω
	end
end

# ╔═╡ 21a32684-1ecb-46d5-9558-f36f3b1ffe5d
"""
	plot_R_distribution(R_potts, R_profile)
"""
function plot_R_distribution(R_potts, R_profile)
	p = plot()
	density!(R_potts, label="Potts", color=1)
	density!(R_profile, label="Profile", color=2)

	vline!([mean(R_potts)], color=1, label="", line=(:dash))
	vline!([mean(R_profile)], color=2, label="", line=(:dash))
	plot!(
		xlabel=L"R(\mathbf{a})/L",
	)
	return p
end

# ╔═╡ 263399ac-838b-4eac-9e47-1d8faf31a122
"""
	scatter_R_profile_potts(R_potts, R_profile; kwargs...)
"""
function scatter_R_profile_potts(
	R_potts, R_profile; marker_args=(;markersize=4, markeralpha=0.5), kwargs...
)
	p = scatter(
		R_profile, R_potts; 
		label="", marker_args...
	)
	
	# lin fit
	linfit = fitlinear(R_profile, R_potts)
	xvals = [.95*minimum(R_profile), 1.0*maximum(R_profile)]
	plot!(
		xvals, linfit.(xvals);
		line=(:black, :dash), label="Pearson R: $(round(linfit.R; sigdigits=2))"
	)
	plot!(;
		xlabel=L"$R(\mathbf{a})/L$ - profile",
		ylabel=L"$R(\mathbf{a})/L$ - Potts",
		kwargs...
	)
end

# ╔═╡ 33034ce9-3b56-4670-b6f6-9b2f8115384c
"""
	scatter_R_potts_energy(R_potts, potts, sequences)
"""
function scatter_R_potts_energy(
	R_potts, potts, sequences; marker_args=(;markersize=4, markeralpha=0.5)
)
    PottsEvolver.set_gauge!(potts)
	E = map(s -> energy(s, potts), sequences)

	p = plot()
	scatter!(
		R_potts, E;
		label="", marker_args...,
	)
	plot!(
		xlabel=L"$R(\mathbf{a})/L$ - Potts",
		ylabel="Energy",
	)
	return p
end

# ╔═╡ 1679eacb-08c7-4692-b8ce-d245e540b727
"""
	scatter_R_potts_CDE(R_potts, potts, sequences)
"""
function scatter_R_potts_CDE(
	R_potts, potts, sequences; marker_args=(;markersize=4, markeralpha=0.5)
)
	CDE = map(s -> PottsEvolver.context_dependent_entropy(s, potts), sequences)

	p = plot()
	scatter!(
		R_potts, CDE;
		label="", marker_args...
	)
	plot!(
		xlabel=L"$R(\mathbf{a})/L$ - Potts",
		ylabel="CDE",
	)
	return p
end

# ╔═╡ 12f72626-bf7b-45ea-982c-a6376354dedb
"""
	make_sequence_rates_plots(family, step_type)
"""
function make_sequence_rates_plots(
	family::AbstractString, step_type::Symbol;
	marker_args=(;markersize=4, markeralpha=.5),
)
	nat_or_sample = :nat
	M = 1000 # max number of sequences to use

	models = get_models_and_omega(family, step_type)
	@unpack potts, profile = models
	@unpack Ω_potts_sample, Ω_potts_nat, Ω_profile_sample, Ω_profile_nat = models
	
	sequences, Ω_potts, Ω_profile = if nat_or_sample == :nat
		get_natural_sequences(family, M), Ω_potts_nat, Ω_profile_nat
	else
		sequences = get_eq_sample(potts, step_type, Ω_potts_sample, M)
		sequences, Ω_potts_sample, Ω_profile_sample
	end

	R_values_potts = compute_R_values(sequences, potts, step_type, Ω_potts)
	R_values_profile = compute_R_values(sequences, profile, step_type, Ω_profile)


	plt_R_distribution = plot_R_distribution(
		R_values_potts, R_values_profile; 
	)
	plt_R_profile_potts = scatter_R_profile_potts(
		R_values_potts, R_values_profile; marker_args
	)
	plt_R_vs_E_potts = scatter_R_potts_energy(
		R_values_potts, potts, sequences; marker_args
	)
	plt_R_vs_CDE_potts = scatter_R_potts_CDE(
		R_values_potts, potts, sequences; marker_args
	)
	

	return (
		plt_R_profile_potts, 
		plt_R_distribution, 
		plt_R_vs_E_potts, 
		plt_R_vs_CDE_potts,
	)
end

# ╔═╡ f4d976c8-e56d-4dba-9438-e26a3671a77e
function main(family="PF00072", step_type=:glauber)
	@info "Testing the script with parameters" family step_type

	return make_sequence_rates_plots(family, step_type)
end

# ╔═╡ cd7b6190-2704-4c75-92a0-c784567aaba9
# ╠═╡ skip_as_script = true
#=╠═╡
p1, p2, p3 = main("PF13354")
  ╠═╡ =#

# ╔═╡ 86de55ef-3c6c-4754-858a-078c7d31322d
#=╠═╡
p1
  ╠═╡ =#

# ╔═╡ c9ac43c2-fbaf-491f-8cd5-df32da172175
#=╠═╡
p2
  ╠═╡ =#

# ╔═╡ ded777a3-fd58-4ad8-90e9-d0bb50511953
#=╠═╡
p3
  ╠═╡ =#

# ╔═╡ dd349c03-eefc-4b35-83a5-a365c9ff9374


# ╔═╡ d3dd4553-4ac3-4da8-ba96-2f1361d445f2


# ╔═╡ Cell order:
# ╠═c5782337-691c-45b6-bc6e-ff738530f73c
# ╠═e508f164-4661-4410-b7c2-d312296495df
# ╟─b16bb0fd-adbe-417f-b2d1-28a9010cbb00
# ╟─b28a218b-099d-43e8-b5b0-05d50c36be85
# ╟─e9e703d7-40df-4d48-a7fd-46bc491ab1a2
# ╟─04a9d0b1-2dcc-4887-9e9d-e7501b5072c3
# ╠═21a32684-1ecb-46d5-9558-f36f3b1ffe5d
# ╠═263399ac-838b-4eac-9e47-1d8faf31a122
# ╠═33034ce9-3b56-4670-b6f6-9b2f8115384c
# ╠═1679eacb-08c7-4692-b8ce-d245e540b727
# ╠═12f72626-bf7b-45ea-982c-a6376354dedb
# ╠═f4d976c8-e56d-4dba-9438-e26a3671a77e
# ╠═cd7b6190-2704-4c75-92a0-c784567aaba9
# ╠═86de55ef-3c6c-4754-858a-078c7d31322d
# ╠═c9ac43c2-fbaf-491f-8cd5-df32da172175
# ╠═ded777a3-fd58-4ad8-90e9-d0bb50511953
# ╠═dd349c03-eefc-4b35-83a5-a365c9ff9374
# ╠═d3dd4553-4ac3-4da8-ba96-2f1361d445f2

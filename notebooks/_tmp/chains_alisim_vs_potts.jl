### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ 7fabb318-b89e-11ef-271e-5d268d17be87
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ d300d673-46a7-466a-a385-73610acd28d0
begin
	using BioSequenceMappings
	using Chain
	using DataFrames
	using DataFramesMeta
	using Distributions
	using JLD2
	using PottsEvolver
	using ContinuousPotts
	using StatsBase
	using StatsPlots
	using YAML
end

# ╔═╡ 89787d99-f68e-4aff-89b0-5fa4c48ea80d
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 9858879d-64d4-4179-9510-1dc0538b6c47
CP.fit_poisson_distribution

# ╔═╡ bb69c35f-7564-4769-a5a0-95a24f546520
Plots.default(; pubfig(18)...)

# ╔═╡ 07a35ecd-ee82-4bbc-80a3-fa45541e7eee
begin
	family = "PF00072"
	L = CP.ref_families[family]["L"]
end

# ╔═╡ 594f0cf1-14e3-4382-8e65-fdd679639c4b
@load datadir("simulated/chains/alisim_potts/", family, "results.jld2") data

# ╔═╡ 95f2f683-8fe0-4a7e-bc8c-ad0c1fcbd7ae
tvals = [x.t for x in first(eachrow(data)).trajectory]

# ╔═╡ 0f8fb005-bbcd-4686-8921-11a716e487a8


# ╔═╡ 5037563a-40f1-4d37-b065-5df433640b3a
md"# Hamming distance to initial sequence"

# ╔═╡ 5b29989d-281e-424d-87c6-0415ae380980
md"""
# Number of observed substitutions per branch

Branches are of length $\text{d}t=0.1$. For continuous markov chain models, we expect an average number of (overall) substitutions $\langle n \rangle = \text{d}t\cdot L$, since the average rate is always one. 
The distribution of $n$ is Poisson: black dashed line. 

*Note*: this probably counts substitutions to the same amino-acid, which are not observed and therefore not counted in here. This might be why the Poisson distribution is off. But then it should be off in the other direction: this is something I need to **understand**. 




"""

# ╔═╡ 56644227-f5b1-4335-8038-7262285b1068
md"# Functions"

# ╔═╡ acd8b0b4-f4ab-4497-97c9-2bd47f60e74a
function plot_substitution_distribution(df, color; kwargs...)
	model = df[1, :model]
	generator = df[1, :generator]
	label = generator * " - " * model 

	dvals = vcat(df.dvals...) * L
	xvals, w = CP.histogram(dvals, 0.01; remove_zeros=true)

	p = plot(xvals, w; label, color)

	# compare with poisson
	## Commented code: Theoretical poisson from model specification
	## does not perfectly stick to the data, probably because of double mutations not seen
	# poisson = Poisson(dt*L)

	## Poisson from data mean
	poisson = Poisson(mean(dvals))
	
	xvals_int = @chain xvals begin
		extrema
		map(x -> round(Int, x), _)
		range(_...)
	end
	plot!(
		xvals_int, pdf.(poisson, xvals_int); 
		label="<n> = $(round(mean(poisson); sigdigits=2))", 
		line=(:black, :dash),
	)
	plot!(;
		ylim = (0., maximum(w)*1.35),
		legend = :topright,
	)
end

# ╔═╡ fd8acf73-76a2-42fe-bb7a-c01d8467cf6f
function plot_hamming_init!(
	p, df, color; 
	plot_individual_roots=true, fit_exponential=true, kwargs...
)
	# df can be a sub dataframe
	model = first(eachrow(df)).model
	generator = first(eachrow(df)).generator
	label = generator * " - " * model 
	
	if plot_individual_roots
		# plot trajectories for all roots 
		for row in eachrow(df)
			plot!(
				p, tvals, row.hvals, label="", line=(color, 3), alpha=0.25,
			)
		end
	end
	# mean hvals
	hvals_mean = mean(df.hvals)
	plot!(p, tvals, hvals_mean; label, line=(color, 6))

	# sat. exponential fit
	if fit_exponential
		(; y0, τ) = CP.fit_sat_exponential(tvals, hvals_mean; τ0=1)
		plot!(
			tvals, map(t -> y0 * (1 .- exp(-t/τ)), tvals),
			label = "", line=(:black, :dash, 4),
		)
	end
	
	# kwargs
	plot!(;kwargs...)
	plot!(
		xlim=(0.1, maximum(tvals)), xscale=:log10,
	)
	
	return p
end

# ╔═╡ d5d4beb8-90d5-4112-ba64-dae8b5e7461f
function plot_hamming_init(df, color; kwargs...)
	p = plot()
	plot_hamming_init!(p, df, color; kwargs...)
end

# ╔═╡ c507f599-4681-4a66-8df0-f5b51b79d3c3
pal = palette(:default);

# ╔═╡ d9b3767f-1e0b-4bda-82cf-1962bd6429bd
function plot_rate_values(df, color; kwargs...)
	model = first(eachrow(df)).model
	generator = first(eachrow(df)).generator
	label = generator * " - " * model 

	# df.rate_vals is a matrix of dimension L x Nreps
	# note: in alisim, the rate of site i varies from simulation to simulation
	# I want to store all values rate_vals in a single big vector for a histogram
	all_rates = map(df.rate_vals) do mat
 		vec(reshape(mat, 1, :)')
	end
	all_rates = vcat(all_rates...)
	mean_rate = round(mean(all_rates); sigdigits=3)
	rvals, w = CP.histogram(all_rates)

	p = plot(rvals, w; label, color)
	vline!([mean_rate]; label="Mean rate: $(mean_rate)", color, alpha=.5, linewidth=5)
	plot!(
		xlabel="Substitution rate", 
		ylim=(1e-6, :auto),
		yscale=:log10
	)
	# compare with Gamma distribution if relevant
	m = match(r"I\{(.*)\}\+GC\{(.*)\}", model)
	if isnothing(m)
		return p
	end

	# careful, overwrites above rvals
	rvals = collect(range(0, maximum(rvals)*1.25, length=100)) 
	# define the gamma
	θ, α = map(x -> parse(Float64, x), m.captures[1:end])
	gamma = Gamma(α, 1/α)
	pdf_theory = pdf.(gamma, rvals)*(1-θ) # pdf without invariant sites
	pdf_theory[1] += θ # adding invariant sites (rvals[0]=0)
	isinf(pdf_theory[1]) && (popfirst!(pdf_theory), popfirst!(rvals)) # removing inf
	pdf_theory /= sum(pdf_theory) # normalizing 
	
	plot!(rvals, pdf_theory, label="", line=(:black, :dash))

	return p
end

# ╔═╡ 37e136b3-715c-4665-84f3-f8688cbe33e1
function position_substitution_rate(trajectory)
	L = length(first(trajectory).seq)
	dt = trajectory[2].t - trajectory[1].t
	count_nomut = zeros(L) # number of timesteps for which pos i did not mutate
	for t in 2:length(trajectory)
		s1 = trajectory[t-1].seq
		s2 = trajectory[t].seq
		for i in 1:L
			if s1[i] == s2[i]
				count_nomut[i] += 1
			end
		end
	end
	count_nomut /= (length(trajectory) - 1)
	return map(p -> -log(p)/dt, count_nomut)
end

# ╔═╡ dc8c30cd-8103-49eb-8a65-e022d0c188d4
dat_byroot = @chain data begin 
	@select _ @byrow begin # create new col hvals with hamming to init
		:generator
		:model
		:rootseq
		:hvals = map(:trajectory) do (_, seq)
			hamming(seq, :rootseq)
		end
		:dvals = map(2:length(:trajectory)) do i
			hamming(:trajectory[i].seq, :trajectory[i-1].seq)
		end
		:rate_vals = position_substitution_rate(:trajectory)
	end
	@groupby(:generator, :model, :rootseq) # group over everything but rep
	@combine begin # average rep -- tuple trick otherwise bug
		:hvals = (mean(:hvals),)
		:dvals = (vcat(:dvals...),) # don't average, we need distrib., not mean
		:rate_vals = (hcat(:rate_vals...),)
	end 
	@rtransform! begin # undo the tuple trick
		:hvals = :hvals[1]
		:dvals = :dvals[1]
		:rate_vals = :rate_vals[1]
	end
end;

# ╔═╡ 3f195754-fd19-4cc0-bd74-34446b37754e
plts_hamming_vs_init = let
	plts = []
	for (i, df) in enumerate(@groupby(dat_byroot, :generator, :model))
		model = first(eachrow(df)).model
		generator = first(eachrow(df)).generator
		kwargs = (
			title = generator * " - " * model,
			xlabel = "evo. distance",
			ylabel = "Hamming to init.",
		ylim = (-0.025, 1.01),
		)
		push!(plts, plot_hamming_init(df, pal[i]; kwargs...))
	end
	plts
end

# ╔═╡ 48949452-36c8-4107-9a73-de27d3d50690
let
	plot(
		plts_hamming_vs_init...;
		layout=grid(2,2), size=(1200, 1200), dpi=200,
	)
end

# ╔═╡ d022b0a9-8467-4205-9923-0cb36c60d595
plts_hamming_vs_init_joint = let
	p = plot()
	for (i, df) in enumerate(@groupby(dat_byroot, :generator, :model))
		model = first(eachrow(df)).model
		generator = first(eachrow(df)).generator
		kwargs = (
			# title = generator * " - " * model,
			xlabel = "evo. distance",
			ylabel = "Hamming to init.",
		)
		plot_hamming_init!(
			p, df, pal[i]; 
			fit_exponential=false, plot_individual_roots=false, kwargs...
		)
	end
	p
end

# ╔═╡ 6253eb69-9b87-4461-9a32-e229de4b7c7a
plts_sub_distribution = let
	plts = []
	for (i, df) in enumerate(@groupby(dat_byroot, :generator, :model))
		model = first(eachrow(df)).model
		generator = first(eachrow(df)).generator
		kwargs = (
			title = generator * " - " * model,
			# xlabel = "evo. distance",
			# ylabel = "Hamming to init.",
		)
		push!(plts, plot_substitution_distribution(df, pal[i]; kwargs...))
	end
	plts
end

# ╔═╡ ad25bcc2-5482-4cd7-a376-d9495a5b2e50
let
	plot(
		plts_sub_distribution...;
		layout=grid(2,2), size=(1200, 1200), dpi=200,
	)
end

# ╔═╡ 8a869db9-967b-4a9b-9771-b12eee7d3c3d
plts_rate_values = let
	plts = []
	for (i, df) in enumerate(@groupby(dat_byroot, :generator, :model))
		model = first(eachrow(df)).model
		generator = first(eachrow(df)).generator
		kwargs = (
			title = generator * " - " * model,
			# xlabel = "evo. distance",
			# ylabel = "Hamming to init.",
		)
		push!(plts, plot_rate_values(df, pal[i]; kwargs...))
	end
	plts
	plot(
		plts...;
		layout=grid(2,2), size=(1200, 1200), dpi=200,
	)
end

# ╔═╡ Cell order:
# ╠═7fabb318-b89e-11ef-271e-5d268d17be87
# ╠═d300d673-46a7-466a-a385-73610acd28d0
# ╠═9858879d-64d4-4179-9510-1dc0538b6c47
# ╠═89787d99-f68e-4aff-89b0-5fa4c48ea80d
# ╠═bb69c35f-7564-4769-a5a0-95a24f546520
# ╠═07a35ecd-ee82-4bbc-80a3-fa45541e7eee
# ╠═594f0cf1-14e3-4382-8e65-fdd679639c4b
# ╠═95f2f683-8fe0-4a7e-bc8c-ad0c1fcbd7ae
# ╠═0f8fb005-bbcd-4686-8921-11a716e487a8
# ╠═dc8c30cd-8103-49eb-8a65-e022d0c188d4
# ╟─5037563a-40f1-4d37-b065-5df433640b3a
# ╟─3f195754-fd19-4cc0-bd74-34446b37754e
# ╟─48949452-36c8-4107-9a73-de27d3d50690
# ╟─d022b0a9-8467-4205-9923-0cb36c60d595
# ╟─6253eb69-9b87-4461-9a32-e229de4b7c7a
# ╟─5b29989d-281e-424d-87c6-0415ae380980
# ╟─ad25bcc2-5482-4cd7-a376-d9495a5b2e50
# ╟─8a869db9-967b-4a9b-9771-b12eee7d3c3d
# ╟─56644227-f5b1-4335-8038-7262285b1068
# ╠═acd8b0b4-f4ab-4497-97c9-2bd47f60e74a
# ╠═fd8acf73-76a2-42fe-bb7a-c01d8467cf6f
# ╠═d5d4beb8-90d5-4112-ba64-dae8b5e7461f
# ╠═c507f599-4681-4a66-8df0-f5b51b79d3c3
# ╠═d9b3767f-1e0b-4bda-82cf-1962bd6429bd
# ╠═37e136b3-715c-4665-84f3-f8688cbe33e1

### A Pluto.jl notebook ###
# v0.20.3

using Markdown
using InteractiveUtils

# ╔═╡ 49d16273-29b0-4ad8-9e4a-7d871998b9c6
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ fb4f8510-c77c-44c0-b7d6-732aa54736f5
begin
	using BioSequenceMappings
	using Chain
	using DataFrames
	using DataFramesMeta
	using PottsEvolver
	using ContinuousPotts
	using StatsBase
	using StatsPlots
end

# ╔═╡ 4f37aa24-7fb4-43c2-be17-71ffd3f37cfe
fam = "PF00072"

# ╔═╡ 15d1c63c-4213-4b7c-bba9-22979477e4de
potts = CP.load_model(family=(fam, "potts"))

# ╔═╡ e86cc677-bdc0-465a-953f-98b7d66030da
L = CP.ref_families[fam]["L"]

# ╔═╡ 013be2b3-154a-4925-b048-e3d4c5d53185
begin
	dt = 50
	T = 1000
	Mchain = length(0:dt:T)
end

# ╔═╡ 40c68594-86ec-4aa0-8c84-1fd98503b58d
init_codon = @chain begin
	mcmc_sample(
		potts, 1, SamplingParameters(Teq=1, burnin=10_000); init=:random_aa
	)
	_.sequences[1]
	CodonSequence(;source=:aa)
end

# ╔═╡ 45da3470-34f3-4f5b-81ea-a79cc6eda52a
sampling_parameters_chain = SamplingParameters(
	Teq=round(Int, dt), burnin=0, 
)

# ╔═╡ 08067cc8-326c-4a6e-b420-25c61243986e
tvals_chain = @chain begin
	mcmc_sample(potts, Mchain, sampling_parameters_chain; init=init_codon)
	_.tvals
end

# ╔═╡ 85598b5b-6c64-4301-a148-b5a9f279aa2a
function hamming_from_init(init; reps=100)
	return mean(1:reps) do _
		sequences = mcmc_sample(
			potts, Mchain, sampling_parameters_chain; init=init,
		).sequences
		map(sequences) do s 
			hamming(CodonSequence(s), init; source=:aa, normalize=false)
		end
	end
end

# ╔═╡ 4238b28f-4a67-4478-be9d-d1ee1967dfc1
function hamming_from_init(; reps=100, n_init=10)
	return map(1:n_init) do _
		init = @chain begin
			mcmc_sample(
				potts, 1, SamplingParameters(Teq=1, burnin=10_000); init=:random_aa
			)
			_.sequences[1]
			CodonSequence(;source=:aa)
		end
		hamming_from_init(init; reps)
	end
end

# ╔═╡ 44d85ac0-5bcb-4517-b3d0-694411ce3aaf
hvals_list = hamming_from_init(; reps=100, n_init=10);

# ╔═╡ 8cdbcbdd-7a37-46ac-b4ee-1ff123e86e23


# ╔═╡ 9ba74247-0707-4172-86d5-a4a69990b843
let 
	hvals_mean = mean(hvals_list)
	(; y0, τ) = CP.fit_sat_exponential(tvals_chain, hvals_mean; τ0=1)

	p = plot()
	plot!(
		p, tvals_chain, hvals_mean; label="chain - init codon", linewidth=4,
	)
	for hvals in hvals_list
		plot!(tvals_chain, hvals, label="", line=(1,0.5), color=1)
	end
	plot!(
		tvals_chain, map(t -> y0*(1-exp(-t/τ)), tvals_chain);
		label="", line=(2, :black, :dash)
	)
	plot!(
		xlim=(dt, maximum(tvals_chain)), xscale=:log10,
	)
	plot!(title = "$(y0) - $τ")
end

# ╔═╡ b54b5a77-b148-48bb-9017-0450adf9f134
let 
	hvals = hamming_from_init(init_codon; reps=100)
	plot(tvals_chain, hvals, label="chain - init codon", linewidth=3)
	(; y0, τ) = CP.fit_sat_exponential(tvals_chain, hvals; τ0=1)
	plot!(
		tvals_chain, map(t -> y0*(1-exp(-t/τ)), tvals_chain);
		label="", line=(:black, :dash)
	)
	plot!(
		xlim=(dt, maximum(tvals_chain)), xscale=:log10,
	)
end

# ╔═╡ Cell order:
# ╠═49d16273-29b0-4ad8-9e4a-7d871998b9c6
# ╠═fb4f8510-c77c-44c0-b7d6-732aa54736f5
# ╠═4f37aa24-7fb4-43c2-be17-71ffd3f37cfe
# ╠═15d1c63c-4213-4b7c-bba9-22979477e4de
# ╠═e86cc677-bdc0-465a-953f-98b7d66030da
# ╠═013be2b3-154a-4925-b048-e3d4c5d53185
# ╠═40c68594-86ec-4aa0-8c84-1fd98503b58d
# ╠═45da3470-34f3-4f5b-81ea-a79cc6eda52a
# ╠═08067cc8-326c-4a6e-b420-25c61243986e
# ╠═85598b5b-6c64-4301-a148-b5a9f279aa2a
# ╠═4238b28f-4a67-4478-be9d-d1ee1967dfc1
# ╠═44d85ac0-5bcb-4517-b3d0-694411ce3aaf
# ╠═8cdbcbdd-7a37-46ac-b4ee-1ff123e86e23
# ╠═9ba74247-0707-4172-86d5-a4a69990b843
# ╠═b54b5a77-b148-48bb-9017-0450adf9f134

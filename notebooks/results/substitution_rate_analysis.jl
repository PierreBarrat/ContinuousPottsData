### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ 9f957a36-f817-11ef-1cd5-b3d2b6aa4bcb
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 0135d484-e68e-4b90-9a93-fde416a097b8
begin
	using BioSequenceMappings
	using DataFrames
	using DataFramesMeta
	using Distributions
	using Logging, LoggingExtras
	using PottsEvolver
	using ContinuousPotts
	using PlutoUI
	using StatsBase
	using StatsPlots
end

# ╔═╡ afaa8b50-aef2-45bd-8a6b-61344bececd8
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ a709e672-935f-4321-8a9d-ca25d93f872c
PlutoUI.TableOfContents()

# ╔═╡ 3f292b67-0471-4d52-b33a-852914416bb8
md"# Setup"

# ╔═╡ a8f687eb-776a-42de-b758-dc9fa28dbb9c
Plots.default(; pubfig(18)...)

# ╔═╡ e9b7a7b6-cc1c-4cb5-8568-43facdd1570c
ref_families = CP.ref_families;

# ╔═╡ a6dd54c9-3046-42af-aa47-869519a69f11
begin
	step_type = :glauber
	aa_or_cod = "aa"
end

# ╔═╡ 32c45d8e-2fef-41ca-8f3d-910681157fae
begin
	fam = "PF00072"
	potts = CP.load_model(family=(fam, "potts"))
	(; L) = size(potts)
	Rmodel = ref_families[fam]["potts"]["av_sub_rate_model"][aa_or_cod][string(step_type)]
	Rnat = ref_families[fam]["potts"]["av_sub_rate_nat"][aa_or_cod][string(step_type)]
end

# ╔═╡ 4f884161-4cf8-430d-a146-d54aa3820a8f
ContinuousPotts.ref_families["PF00072"]["potts"]["av_sub_rate_model"]

# ╔═╡ 57230a64-87ca-47c5-9a0b-af67df7a4e1a
ContinuousPotts.ref_families["PF00072"]["profile"]["av_sub_rate_model"]

# ╔═╡ 458a79c4-aee2-42ea-97a8-944b121855c1
random_s0 = aa_or_cod == "aa" ? AASequence(L) : CodonSequence(L);

# ╔═╡ 087b165a-3bfe-4d09-b1ae-904c62fe4775
aln_nat = let
	aln = read_fasta(projectdir(ref_families[fam]["alignment"]))
	if aa_or_cod == "aa"
		map(AASequence, aln)
	elseif aa_or_cod == "codon"
		map(CodonSequence, aln)
	else
		error()
	end
end

# ╔═╡ b3fc792c-8583-4359-a3d2-d9a565b950ce
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:continuous,
		step_type,
		Teq=25,
		burnin=250,
		substitution_rate=Rmodel,
	)
	mcmc_sample(
		potts, 1000, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	)
end

# ╔═╡ c4fb2187-5b04-4539-92cc-3dfa356ba1c6
energies_eq = map(s -> energy(s, potts), eq_sample.sequences)

# ╔═╡ 2e254a28-f611-4d7c-8458-6ef036cb5cf9
md"""
# Total substitution rate distribution
"""

# ╔═╡ a47b2783-07be-45d3-a238-65f81387f0a3
md"""
`R` is the average unscaled global substitution rate. For a given sequence $s$, we can compute 

$$R_s = \sum_{s'} \tilde{Q}_{s s'}.$$

There is a ~ above $Q$ because it is the non-scaled transition rate matrix. *i.e.* the one computed from metropolis/glauber/... rules. 
Then $R = \langle R_s \rangle$ where the average runs over the equilibrium distribution of sequences. 

In the code, substitution rates are scaled to $L$. The number of substitutions in a sequence for time $t$ is 

$$n_{sub}(s, t) = \frac{R_s}{R} L t.$$

We define the ratio 

$$r_s = \frac{R_s}{R}L$$

which is stored `R_values` below (for some set of sequences). It is the *total scaled substitution rate*. Note that we should always have

$$\langle r_s \rangle = L$$
"""

# ╔═╡ 6fe6b62f-b5d8-45d9-bc5a-c625f358f998
R_values = map(eq_sample.sequences) do s
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	sum(Q) / Rmodel * L
end

# ╔═╡ 3aa56ac3-aa9b-452d-8986-d43cf6337480
plotsdir()

# ╔═╡ dc87c1b6-8604-4c15-9b63-2ba0fad24a24
md"# Computed vs observed substitution rate (global)"

# ╔═╡ 0b89c01c-3b22-4923-9b98-e0a24e34c276
md"""
Correlation between number of substitutions in a short time and substitution rate (safety check)
"""

# ╔═╡ 315b13c1-e37a-4e27-9c28-634ab092fc37
let p = plot()
	t = 0.01
	idx = 1:50:length(R_values)
	state = PottsEvolver.CTMCState(first(eq_sample.sequences))
	subrate_empirical = map(eq_sample.sequences[idx]) do s
		nsubs = empirical_sub_number(s, potts, t; repetitions=500, state)
		mean(nsubs) / t
	end

	scatter!(R_values[idx], subrate_empirical, label="")
	plot!(
		[extrema(R_values)...], [extrema(R_values)...];
		line=(:black, :dash), label=""
	)
	plot!(
		xlabel="Expected total sub. rate",
		ylabel="Empirical sub. rate",
		title="For a set of equilibrium sequences",
	)
end

# ╔═╡ fc5dcc45-e2d0-4809-bf3c-f72be68c05ea
R_values

# ╔═╡ 6d3c8b79-fdaa-4d8b-8acd-c4574e60df60
let p = plot()
	# Pick sequences with "extreme" substitution rates
	perm = sortperm(R_values)
	idx = [3, round(Int, length(R_values)/2), length(R_values)-3]
	
	t = 0.01
	for (i, js) in enumerate(perm[idx])
		s0 = eq_sample.sequences[js]
		x = countmap(empirical_sub_number(s0, potts, t; repetitions=5000))
		nsubs = collect(keys(x))
		counts = collect(values(x))
	
		scatter!(
			p, nsubs, counts / sum(counts);
			color=i, label="Expected R: $(round(R_values[js]; sigdigits=3))"
		)

		# expected Poisson
		λ = R_values[js] * t
		xvals = sort(nsubs)
		yvals = map(x -> pdf(Poisson(λ), x), xvals) 
		plot!(
			xvals, yvals; 
			color=i, label="Poisson($(round(R_values[js]; sigdigits=3)))"
		)
	end

	plot!(
		xlabel="Number of substitutions in time $t",
		ylabel="Probability", 
		title="Number of substitutions\n empirical and expected Poisson distribution"
	)
end

# ╔═╡ b69c7a79-65c2-4cea-87d0-c1d007c933fd
"""
	empirical_sub_number(s0, potts, t)

Start a chain at `s0` and compute the total number of substitutions in time `t`. 
`step_type` is used in the function, but is not an argument (global).
"""
function empirical_sub_number(
	s0, potts, t; repetitions=1000, state=PottsEvolver.CTMCState(copy(s0))
)
	debug_logger = ConsoleLogger(stderr, Logging.Debug)
	parameters = SamplingParameters()
	return nsub = map(1:repetitions) do _
		PottsEvolver.reset!(state)
		state.R = Rmodel
		copy!(state.seq, s0)
		_, nsub = PottsEvolver.mcmc_steps!(state, potts, t, step_type)
		nsub
	end
end

# ╔═╡ 117b5e77-7bb5-4001-8f5e-a7f57d87ce50
md"# Site-specific substituion rate"

# ╔═╡ fb562420-a7ea-41af-9e5a-68ec4046a3dc
md"""
Starting from a given sequence $s$, the substitution matrix is of shape $q\times L$ and $Q_{ai}$ gives the rate of the mutation $a$ at site $i$. The total unscaled substitution rate for site $i$ is therefore $R_s(i) = \sum_a Q_{ai}$.
We define

$$r_s(i) = \frac{\sum_a Q_{ai}}{R}L$$

such that $\sum_i r_s(i) = r_s$. $r_s(i)$ is the scaled substitution rate which is used in the PottsEvolver code. We expect the number of substitutions at site $i$ in time $t$ to be equal to 

$$n_i(t) = r_s(i) t.$$

The plot below shows that this holds. 

"""

# ╔═╡ 366d1136-01c7-44cc-9b85-d4e710d3f0d6
function empirical_sub_number_persite(
	s0, potts, t; repetitions=1000, state=PottsEvolver.CTMCState(copy(s0))
)
	debug_logger = ConsoleLogger(stderr, Logging.Debug)
	parameters = SamplingParameters()
	return nsub = mean(1:repetitions) do _
		PottsEvolver.reset!(state)
		state.R = Rmodel
		copy!(state.seq, s0)
		s2, nsub = PottsEvolver.mcmc_steps!(state, potts, t, step_type)
		s0.seq .!= s2.seq
	end
end

# ╔═╡ f1398dd6-5035-49e9-8e02-fcf1669764cc
let p = plot()
	s = rand(eq_sample.sequences)
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	Ri = map(sum, eachcol(Q)) / Rmodel * L # r_s(i)

	t = 0.01
	Ri_emp = empirical_sub_number_persite(s, potts, t; repetitions=2_000) / t
	

	scatter!(Ri, Ri_emp, label="")
	plot!([extrema(Ri)...], [extrema(Ri)...], line=(:black, :dash), label="")
	plot!(
		xlabel="Expected sub. rate",
		ylabel="Empirical sub. rate",
		title="Site-specific sub. rate",
	)
end

# ╔═╡ 4a922cb0-bea4-4e36-a61e-252ca065a3ba
md"""
### Distribution of site specific sub. rates
For a given sequence, can I fit the distribution of $\{r_s(i)\}$ with a Gamma distribution? 

Note that we have 

$$\frac{\left\langle \sum_i r_s(i) \right\rangle}{L} = 1$$

where the average is over the sequences $s$. 
However, fixing the sequence $s$, we have 

$$\frac{\sum_i r_s(i)}{L} = \frac{r_s}{L}$$

which can be different from $1$ since the substitution rate varies from sequence to sequence. For a given sequence $s$, we should thus check whether the numbers $r_s(i)$ are distributed according to a Gamma of mean $r_s/L$. This has just one parameter, so it should be easy enough. 
"""

# ╔═╡ 9cd07f1e-c2f2-43aa-90aa-70c42ebec88b
let p = plot()
	# site-specific sub. rates for some sequence
	s = eq_sample.sequences[6]
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	Ri = map(sum, eachcol(Q)) / Rmodel * L # r_s(i)
	R = round(mean(Ri); sigdigits=2) # mean sub rate for this sequence

	# Gamma fit
	# we expect a/b = <r> (=R)
	G = fit(Gamma, Ri)
	(α, θ) = params(G)
	a, b = round(α, sigdigits=3), round(1/θ, sigdigits=3)

	# b = 1
	# a = mean(Ri)*b
	# G = Gamma(a, 1/b)

	# Plot
	rvals = range(0, 4, length=100)
	histogram!(
		Ri, normalize=:pdf;
		bins=range(0, 4, length=25), label="<r> = $R", linewidth=0.5,
	)
	plot!(
		rvals, [pdf(G, r) for r in rvals];
		line=(:black, 2), label="Γ(a=$a, b=$b)",
	)

	plot!(
		xlabel="Site-specific sub. rate",
		ylabel="pdf",
		title="Site specific rates are compatible with Gamma"
	)
end

# ╔═╡ 8342d1ce-8c2e-4a2e-88c2-d0e367a130b0
md"""
### Sequence-averaged site-specific rates. 

$$\langle r_s(i) \rangle$$

with the average running over sequences. This does not follow a Gamma distribution at all! 

However, the *concatenated* $r_s(i)$, *i.e.*

$$r = [r_{s_1}(1), \ldots, r_{s_1}(L), r_{s_2}(1), \ldots]$$

follows a Gamma distribution quite nicely
"""

# ╔═╡ 6735ec69-9932-4733-a873-14e43d636d13
Ri_concat = mapreduce(vcat, eq_sample.sequences) do s
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	Ri = map(sum, eachcol(Q)) / Rmodel * L
end

# ╔═╡ cd5965f2-60cd-4688-970e-5661dab9a0f2
let p = plot()
	# To check: average over sites of the average over sequences -- expect 1
	R = round(mean(Ri_concat); sigdigits=3)
	# Gamma fit
	# we expect a/b = <r> (=R)
	G = fit(Gamma, Ri_concat)
	(α, θ) = params(G)
	a, b = round(α, sigdigits=3), round(1/θ, sigdigits=3)

	lk = round(sum(r -> log(pdf(G, r)), Ri_concat); sigdigits=4)

	Rnull = rand(G, length(Ri_concat))
	null_lk = round(sum(r -> log(pdf(G, r)), Rnull); sigdigits=4)
	
	# Plot
	rvals = range(0, maximum(Ri_concat), length=100)
	histogram!(
		Ri_concat, normalize=:pdf;
		bins=range(0, maximum(Ri_concat), length=25), 
		label="<r> = $(R)", 
		linewidth=0.5,
	)
	plot!(
		rvals, [pdf(G, r) for r in rvals];
		line=(:black, 2), label="Γ(a=$a, b=$b)",
	)

	plot!(
		xlabel="Site-specific sub. rate",
		ylabel="pdf",
		title="Concatenated site specific sub. rate\n Lk of fit: $lk Lk of null: $(null_lk)"
	)
end

# ╔═╡ 802bbf0e-634f-48b7-bb88-b056b57511cf
md"""
### Parameters of the Gamma fit
"""

# ╔═╡ 5e07148b-bafd-4f57-9967-b1268421b06a
a_values, b_values = let
	P = map(eq_sample.sequences) do s 
		Q = PottsEvolver.transition_rates(s, potts, step_type)
		Ri = map(sum, eachcol(Q)) / Rmodel * L
		G = fit(Gamma, Ri)
		a, θ = params(G)
		(; a, b=1/θ)
	end
	[p.a for p in P], [p.b for p in P]
end

# ╔═╡ f45f4a35-755f-48fa-9964-0f1cd2e61af9
let 
	p1 = scatter(a_values, b_values, marker=(6, stroke(0), 0.75), label="")
	plot!(
		xlabel="a",
		ylabel="b",
		title="Parameters of Gamma fit\n One point = one eq. sequence"
	)
	
	p2 = plot()
	ma, sa = round.(mean_and_std(a_values); sigdigits=2)
	mb, sb = round.(mean_and_std(b_values); sigdigits=2)
	
	density!(a_values, label="a - m=$ma, σ=$sa")
	density!(b_values, label="b - m=$mb, σ=$sb")

	plot!(
		xlabel="a or b",
		title="Distribution of parameters of Gamma fit"
	)

	plot(p1, p2, layout=(1,2), size=(1200,800))
end

# ╔═╡ 31d8acac-2926-4a69-981e-c02253478bcd
md"### Quality of the Gamma fit"

# ╔═╡ 0be5962b-618d-49b0-9345-08d361316421
md"""
For a given sequence we have the rates $r_s(i)$ for each site. I fit a Gamma distribution so as to maximize the likelihood: 

$$\mathcal{L} = \prod_i P(r_s(i) \vert a, b)$$

where $(a, b)$ are the parameters of the Gamma distribution. 
Below is the distribution of the values of the maximum likelihood for the set of equilibrium sequences. 
For some sequences, the Gamma distribution is an extremely good fit. It seems extremely bad for others. 

To have a null model, I generate artificial datasets $r_s'(i)$ from a fixed Gamma distribution, and also plot the distribution of likelihood. 

_Note_: Checking the docs of Distributions.jl, it indeed seems to do a MLE. 
"""

# ╔═╡ accc224e-b924-4681-b4b6-bfad6074b0a6
gamma_likelihood = map(eq_sample.sequences) do s 
	Q = PottsEvolver.transition_rates(s, potts, step_type)
	Ri = map(sum, eachcol(Q)) / Rmodel * L
	G = fit(Gamma, Ri)
	sum(r -> log(pdf(G, r)), Ri)
end

# ╔═╡ 6dfd8a42-9e86-4021-83fe-0f9365013ed5
gamma_likelihood_null = let
	a_dist = Normal(0.6, 0.11)
	b_dist = Normal(0.6, 0.08)
	map(1:1000) do _ 
		a = rand(a_dist)
		b = rand(b_dist)
		X = rand(Gamma(a, 1/b), L)
		G = fit(Gamma, X)
		sum(x -> log(pdf(G, x)), X)
	end
end

# ╔═╡ 4e5daee5-a8dc-4919-b7c7-d04a98c27ee7
let p = plot()
	density!(gamma_likelihood, label="")
	# density!(gamma_fixedscale_likelihood, label="Fixed b=1")
	density!(gamma_likelihood_null, line=(:black, :dash), label="Null model")
	plot!(
		xlabel="Likelihood",
		ylabel="",
		title="Likelihood of best Gamma fit for eq. sequences"
	)
end

# ╔═╡ 0964997f-acfd-4633-a67c-4dff85b837f0
md"""
# Dependence on energy of sequence

How do the rates depend on the energy of the sequence $s$? 
"""

# ╔═╡ 6db1af48-2352-458d-a064-8e9cc6bcbb7d
let p = plot()
	scatter!(
		R_values/L, energies_eq; label="", marker=(7, stroke(0), 0.5))
	plot!(
		xlabel="Total sub. rate (scaled)",
		ylabel="Energy",
		title="For equilibrium sequences"
	)
end

# ╔═╡ 57b69039-c34a-453d-868f-20fcb01ccf90
let p = plot()
	scatter!(
		energies_eq, gamma_likelihood; label="", marker=(7, stroke(0), 0.5))
	plot!(
		xlabel="Energy",
		ylabel="Lk. of gamma fit",
		title="For equilibrium sequences"
	)
end

# ╔═╡ 401f0244-f92c-4ac7-b08f-5da75fd646b6
md"# Dependence on the CDE"

# ╔═╡ 068ee44d-a3c8-48bd-bbb5-14ef45748d37
let p = plot()
	CDE = map(eq_sample.sequences) do s
		PottsEvolver.context_dependent_entropy(s, potts)
	end
	scatter!(CDE, R_values/L, label="", marker=(7, .5, stroke(0)))
	plot!(
		xlabel="CDE",
		ylabel="Total sub. rate (scaled)",
	)
end

# ╔═╡ f14e8be4-ddff-464b-ac46-12304efd0b20
md"""
# Quality of alignment

Compare the alignment generated by continuous sampling to another one generated using discrete sampling and longer equilibration times.
"""

# ╔═╡ 40c5448f-9450-4377-8e6d-6f31b17cc19b
eq_sample_discrete = let
	# very long equilibration here
	params = SamplingParameters(;
		sampling_type=:discrete,
		Teq=50*L,
		burnin=500*L,
	)
	mcmc_sample(
		potts, 1000, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	)
end

# ╔═╡ 3340f8d4-02a8-4e2a-8dd4-0d04a044cafb
energies_eq_discrete = map(s -> energy(s, potts), eq_sample_discrete.sequences)

# ╔═╡ 0318a668-6f7b-46c2-839a-5392f0516861
energies_nat = map(s -> energy(s, potts), aln_nat)

# ╔═╡ 8ae27f87-88d2-40de-857b-63ed6aca5a92
let p = plot()
	density!(energies_eq, label="continuous")
	density!(energies_eq_discrete, label="discrete")
	density!(energies_nat, label="natural", line=(:black, :dash))
	plot!(
		xlabel="Energy",
		title="Energy distribution - check"
	)
end

# ╔═╡ ebc7e60d-3207-436a-a391-047532a44d83
let p = plot()
	aln_discrete = Alignment(eq_sample_discrete.sequences)
	aln_cont = Alignment(eq_sample.sequences)
	aln_nat = Alignment(aln_nat)
	
	C_discrete = @chain aln_discrete begin
		pairwise_correlations(; as_mat=true)
		CP.upperpart_as_vec
	end
	C_cont = @chain aln_cont begin
		pairwise_correlations(; as_mat=true)
		CP.upperpart_as_vec
	end
	C_nat = @chain aln_nat begin
		pairwise_correlations(; as_mat=true)
		CP.upperpart_as_vec
	end
	idx = 1:25:length(C_cont)

	scatter!(
		C_cont[idx], C_nat[idx];
		marker=(stroke(0), 5, 0.5), label=""
	)
	plot!([extrema(C_cont)...], [extrema(C_cont)...]; line=(:black, :dash), label="")
	plot!(
		xlabel="C - continuous",
		ylabel="C - natural",
		title="Pairwise correlations: check"
	)
end

# ╔═╡ a57cf0df-1e2f-448b-a531-45c4c9bd67d5
function sequence_sub_rate(seq, potts, step_type)
	Rav = ref_families[fam]["potts"]["av_sub_rate_model"][aa_or_cod][string(step_type)]
	
	Q = PottsEvolver.transition_rates(seq, potts, step_type)
	sum(Q) / Rav * size(potts).L
	end

# ╔═╡ ee864c7f-e149-4bbb-bc0e-d6ebd4f396c4
let p = plot()
	for step_type in (:glauber, :gibbs)
		Rvals = map(s -> sequence_sub_rate(s, potts, step_type), eq_sample.sequences)
		density!(Rvals, label=string(step_type))
	end
	vline!([L], line=(:black, :dash), label="L=$L")
	plot!(
		xlabel="Rs",
		title="Distribution of Rs"
	)
	# savefig(plotsdir(""))
end

# ╔═╡ Cell order:
# ╠═9f957a36-f817-11ef-1cd5-b3d2b6aa4bcb
# ╠═0135d484-e68e-4b90-9a93-fde416a097b8
# ╠═a709e672-935f-4321-8a9d-ca25d93f872c
# ╟─3f292b67-0471-4d52-b33a-852914416bb8
# ╠═afaa8b50-aef2-45bd-8a6b-61344bececd8
# ╠═a8f687eb-776a-42de-b758-dc9fa28dbb9c
# ╠═e9b7a7b6-cc1c-4cb5-8568-43facdd1570c
# ╠═a6dd54c9-3046-42af-aa47-869519a69f11
# ╠═32c45d8e-2fef-41ca-8f3d-910681157fae
# ╠═4f884161-4cf8-430d-a146-d54aa3820a8f
# ╠═57230a64-87ca-47c5-9a0b-af67df7a4e1a
# ╠═458a79c4-aee2-42ea-97a8-944b121855c1
# ╠═087b165a-3bfe-4d09-b1ae-904c62fe4775
# ╠═b3fc792c-8583-4359-a3d2-d9a565b950ce
# ╠═c4fb2187-5b04-4539-92cc-3dfa356ba1c6
# ╟─2e254a28-f611-4d7c-8458-6ef036cb5cf9
# ╟─a47b2783-07be-45d3-a238-65f81387f0a3
# ╠═6fe6b62f-b5d8-45d9-bc5a-c625f358f998
# ╠═ee864c7f-e149-4bbb-bc0e-d6ebd4f396c4
# ╠═3aa56ac3-aa9b-452d-8986-d43cf6337480
# ╟─dc87c1b6-8604-4c15-9b63-2ba0fad24a24
# ╟─0b89c01c-3b22-4923-9b98-e0a24e34c276
# ╟─315b13c1-e37a-4e27-9c28-634ab092fc37
# ╠═fc5dcc45-e2d0-4809-bf3c-f72be68c05ea
# ╟─6d3c8b79-fdaa-4d8b-8acd-c4574e60df60
# ╟─b69c7a79-65c2-4cea-87d0-c1d007c933fd
# ╟─117b5e77-7bb5-4001-8f5e-a7f57d87ce50
# ╟─fb562420-a7ea-41af-9e5a-68ec4046a3dc
# ╠═366d1136-01c7-44cc-9b85-d4e710d3f0d6
# ╟─f1398dd6-5035-49e9-8e02-fcf1669764cc
# ╟─4a922cb0-bea4-4e36-a61e-252ca065a3ba
# ╟─9cd07f1e-c2f2-43aa-90aa-70c42ebec88b
# ╟─8342d1ce-8c2e-4a2e-88c2-d0e367a130b0
# ╠═6735ec69-9932-4733-a873-14e43d636d13
# ╟─cd5965f2-60cd-4688-970e-5661dab9a0f2
# ╟─802bbf0e-634f-48b7-bb88-b056b57511cf
# ╠═5e07148b-bafd-4f57-9967-b1268421b06a
# ╟─f45f4a35-755f-48fa-9964-0f1cd2e61af9
# ╟─31d8acac-2926-4a69-981e-c02253478bcd
# ╟─0be5962b-618d-49b0-9345-08d361316421
# ╠═accc224e-b924-4681-b4b6-bfad6074b0a6
# ╠═6dfd8a42-9e86-4021-83fe-0f9365013ed5
# ╟─4e5daee5-a8dc-4919-b7c7-d04a98c27ee7
# ╟─0964997f-acfd-4633-a67c-4dff85b837f0
# ╟─6db1af48-2352-458d-a064-8e9cc6bcbb7d
# ╟─57b69039-c34a-453d-868f-20fcb01ccf90
# ╟─401f0244-f92c-4ac7-b08f-5da75fd646b6
# ╠═068ee44d-a3c8-48bd-bbb5-14ef45748d37
# ╟─f14e8be4-ddff-464b-ac46-12304efd0b20
# ╠═40c5448f-9450-4377-8e6d-6f31b17cc19b
# ╠═3340f8d4-02a8-4e2a-8dd4-0d04a044cafb
# ╠═0318a668-6f7b-46c2-839a-5392f0516861
# ╟─8ae27f87-88d2-40de-857b-63ed6aca5a92
# ╟─ebc7e60d-3207-436a-a391-047532a44d83
# ╠═a57cf0df-1e2f-448b-a531-45c4c9bd67d5

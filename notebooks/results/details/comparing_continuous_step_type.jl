### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ e99ec6ee-0354-11f0-1404-a9ef7d621089
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 7fc08dcd-d7d0-4150-8b57-b40c8bcd2c14
begin
	using DataFrames
	using DataFramesMeta
	using PottsEvolver
	using ContinuousPotts
	using StatsBase
	using StatsPlots
end

# ╔═╡ 59a19054-63b7-4d0d-aa6e-accec77a9ca9
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 4ac0ebba-af8c-4d10-9c95-4b80463cfa1c
md"# Setup"

# ╔═╡ eaa8c67e-0365-4a08-a9b2-8459af24fc13
Plots.default(; pubfig(18)...)

# ╔═╡ c3bbf96b-f6d1-4e6d-a5e3-e40576d38ecc
mm = Plots.PlotMeasures.mm

# ╔═╡ df5630de-29e7-4b99-a3df-bbbbf5362190
ref_families = CP.ref_families;

# ╔═╡ b22d2ce4-ca61-484d-8d6f-0b62abdc65b3
aa_or_cod = "aa"

# ╔═╡ 93eb2631-7cbc-4569-a833-9fee11d60afc
ref_col = :glauber # with respect to what are we plotting

# ╔═╡ 3f67deb3-b5ba-4e07-b82d-f68c2740a0f5
begin
	fam = "PF00072"
	potts = CP.load_model(family=(fam, "potts"))
	(; L) = size(potts)
end

# ╔═╡ e012fede-79c6-45ca-8a7b-9c7c474a9dcf
md"""
# Substitution rates: summary
"""

# ╔═╡ 93348ee1-4fd6-466c-97fe-385643a4f9f2
md"""
Consider a sequence $s$. The substitution rate at site $i$ and for state $a$ is $q_{ia}$: this is the rate at which $s_i$ mutates to $a$. 
Note that $q_{ia}$ depends on the step type: we have $q_{ia}^{gibbs}$, $q_{ia}^{glauber}$, etc...
The total substitution rate for sequence $s$ is 

$$\mathbf{Q}(s) = \sum_{i, a} q_{ia}.$$

*Notes*: 
-  $q_{ia}=0$ if $s_i=a$;
- in the following, the rates are scaled by $R^{step-type}$ such that  $\langle \mathbf{Q}(s) \rangle = L$ with $L$ the length of the sequences.
"""

# ╔═╡ 2a5f53bd-8e0a-4a80-b267-debd31a52266
md"""
Let us call $\sigma(s, i, a)$ the sequence that is obtained after doing the mutation $s_i \rightarrow a$. 

For Glauber, Metropolis or square-root dynamics, the rate $q_{ia}$ depends only on the difference of energy between $s$ and $\sigma(i,a)$. 
For instance, if $\Delta E = E(\sigma(i,a)) - E(s)$: 

$$\begin{align}
q_{ia}^{glauber} &= \frac{1}{1+e^{\Delta E}}\\
q_{ia}^{sqrt} &= e^{-\Delta E/2}\\
q_{ia}^{metro} &= \begin{cases}
	e^{-\Delta E} \quad \text{if } \Delta E > 0\\
	1 \quad \text{otherwise}
\end{cases}
\end{align}$$

On the other hand, the Gibbs transition rate depends on the energy of other sequences: 

$$q_{ia}^{gibbs} = \frac{e^{-E(\sigma(s, i, a))}}{Z_i},$$

where

$$Z_i = \sum_b e^{-E(\sigma(s,i,b))}.$$

The consequence is that $q_{ia}^{gibbs}$ depends on the energy of all sequences $\sigma(s,i,\cdot)$, that is all mutants of $s$ at position $i$. 
"""

# ╔═╡ 4cd0c312-db7f-4025-b56f-964302cf95ac
md"## Eq. sample and sub. rates"

# ╔═╡ a45eb731-0368-4ade-a05d-5908be7a8672
md"""
`eq_sample` is simply an equilibrium sample from the potts model. 
"""

# ╔═╡ 5d99b491-694e-429a-aa3e-22b61dbe3eef
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:continuous,
		step_type=:gibbs,
		Teq=25,
		burnin=250,
		substitution_rate=250, # does not matter too much as long as Teq is large
		# in general, I do not want this func to depend on other parameters
		# to avoid running it every time
	)
	random_s0 = aa_or_cod == "aa" ? AASequence(L) : CodonSequence(L);
	sequences = mcmc_sample(
		potts, 250, params; 
		init=random_s0, progress_meter=false, alignment_output=false
	).sequences
end

# ╔═╡ 992d5948-8411-4616-b4ac-c1d0027c7788
step_types = [:glauber, :metropolis, :sqrt, :mutsel, :gibbs]

# ╔═╡ cbc31470-b825-48dd-b57d-8caf73ed2cec
step_type_color = let
	pal = palette(:default)
	Dict(s => pal[i] for (i,s) in enumerate(filter(!=(ref_col), step_types)))
end

# ╔═╡ ff61bd38-be98-40c8-baf1-8adaf77191e9
md"""
`Rav_steptypes` stores the average sequence substitution rate for a given step type. 
If $\mathbf{Q}(s)$ is the substitution rate from sequence $s$ using some step type, then the dictionary stores the value 

$$R = \sum_{s} \mathbf{Q}(s)P(s)$$

where $P$ is the equilibrium distribution. 
Values of $R$ have been computed previously and stored in a file. 
"""

# ╔═╡ 1e8b02d9-a1b2-42f0-991c-6427600b85b5
Rav_steptypes = Dict(
	s => CP.ref_families[fam]["potts"]["av_sub_rate_model"]["aa"][string(s)]/L 
	for s in step_types
)

# ╔═╡ 9ea2314f-22a8-4a8e-aca5-6637d4ce6619
md"""
`refseq` below corresponds to $s$ in the text. It is the sequence from which substitution rates are calculated. 
"""

# ╔═╡ 82c9f968-5313-4008-b592-bae79f97e982
refseq = argmax(eq_sample) do s
	energy(s, potts)
end

# ╔═╡ 1c03adfd-c6a2-448b-b989-6792d5097d62
md"""
# Individual transition rates

We study the values $q_{ia}$ for different step types and a fixed initial sequence (equilibrium).
"""

# ╔═╡ 4e3c5244-5efd-4785-a7d6-82b1ecb19be6
begin
	function all_transition_rates(seq, potts, step_type)
		Q = PottsEvolver.transition_rates(seq, potts, step_type)
		return vcat(eachcol(Q)...) / Rav_steptypes[step_type]
	end
	function all_transition_rates(seq, potts; seqid=seq)
		L = length(seq)
		q = aa_or_cod == "aa" ? 21 : error("think a sec in case of codon")
		df = DataFrame(seqid=[copy(seqid) for _ in 1:q*L])
		df.pos = vcat([i*ones(Int, q) for i in 1:L]...)
		df.state = repeat(collect(1:q), L)
		for step_type in step_types
			df[:, Symbol(step_type)] = all_transition_rates(seq, potts, step_type)
		end
		return df
	end
end

# ╔═╡ 3626f3bf-3cb5-44c0-84b5-774f70175bc8
let
	Q = PottsEvolver.transition_rates(refseq, potts, :mutsel)
	Rav_steptypes[:mutsel]
end

# ╔═╡ c66169e4-939c-498e-8cfe-8f13313527cf
all_subrate = all_transition_rates(refseq, potts; seqid=1)

# ╔═╡ 0196652c-e254-46a6-b9b7-3aaea27b442f
all_subrate_plots = map(filter(!=(:glauber), step_types)) do step_type
	p = plot()
	pal = palette(:redsblues, 1:L)
	# grouping by pos below if I ever want to color the dots differently 
	# based on i
	# I tried and it seems useless
	for (group, df) in pairs(@groupby(all_subrate, :pos))
		i = group.pos
		# mod(i, 25) != 0 && continue
		@df df scatter!(
			p, cols(ref_col), cols(step_type);
			label="", color=step_type_color[step_type], marker=(8, stroke(0), .5),
		)
	end
	plot!(
		xlabel="Sub. rate $(ref_col)",
		ylabel="Sub. rate $(step_type)",
		title="Individual substution rates",
	)
end

# ╔═╡ 56279268-bf98-406a-b375-0ce0543461a3
md"""
Below are plots of $q_{ia}$ for one particular equilibrium sequence. 
As expected, there is a perfect functional dependence between $q^{glauber}_{ia}$ and $q^{metro / sqrt}_{ia}$.  
However, the same cannot be said for Gibbs since $q^{gibbs}$ depends on more than just one energy difference.
"""

# ╔═╡ ecab0616-7f44-4c37-8185-4f64844048ce
plot(
	all_subrate_plots...,
	layout=grid(1,length(step_types)), size=(2000, 500), left_margin=10mm, bottom_margin=12mm,
)

# ╔═╡ fe834ff8-83b5-4bac-8c70-b9a0d941c83e
md"""
# Site-specific substitution rates
"""

# ╔═╡ 5373c46f-a8c1-4559-86c3-c6fd80eecbdd
md"""
We define the site-specific substituion rate (for a fixed sequence $s$) as 

$$q_i = \sum_a q_{ia}.$$

It also depends on the step type. 
For Metropolis, Glauber and square-root, $q_i$ depends on the set of energies $\{\Delta E(i, a)\}_a$ between mutants $\sigma(s, i, a)$ for all states $a$ and the original sequence $s$. 
A transition rate function is applied to all the $\Delta E$, and the result is summed.
Note that this breaks the perfect functional dependence between step types, in the sense that $q_i^{metro}$ is not a function of $q_i^{glauber}$.  

"""

# ╔═╡ 02629ed8-7d65-4887-8e51-5fc5144467db
md"""
For Gibbs, there is a nice simplification. We have 

$$q_{ia}^{gibbs} = \frac{e^{-E(\sigma(s, i, a))}}{\sum_a e^{-E(\sigma(s, i, a)}} = \frac{e^{-E(\sigma(s, i, a))}}{Z_i}$$

if $a \neq s_i$, and $q_{ia}^{gibbs}=0$ if $a=s_i$. 

Summing this over $a$, we obtain 

$$\begin{align}
q_i^{gibbs} &= \frac{Z_i - e^{-E(s)}}{Z_i}\\
&= 1 - \frac{e^{-E(s)}}{Z_i}.
\end{align}$$
This gives the following limits: 

$$E(s)\rightarrow \infty: q_i^{gibbs} \rightarrow 1$$
and

$$E(s)\rightarrow -\infty: Z_i \simeq e^{-E(s)} \text{ and } q_i^{gibbs} \rightarrow 0.$$
Importantly, the Gibbs rate saturates at $1$ and does not scale with the number of states $q$. This is different for the other rates, where we expect $\sum_a q_{ia}$ to scale with $q$. 

*Note*: since the rates are scaled, $q_i^{gibbs}$ will not saturate at $1$ but at $1/R^{gibbs}$.
"""

# ╔═╡ 4e76e087-53ff-4bfc-b136-4ea30d036170
md"""
*Second note*: Remember that the rates are scaled so that 

$$\langle q \rangle = 1$$
where the average is over the starting sequences $s$ and over sites. 
"""

# ╔═╡ 53e77a3a-1c38-4a6d-ab2c-23890557087a


# ╔═╡ 8e686d63-d9b5-4ac6-927c-86caccc5aef4
site_subrate = @chain all_subrate begin
	@groupby :pos
	@combine begin 
		:glauber = sum(:glauber)
		:metropolis = sum(:metropolis)
		:sqrt = sum(:sqrt)
		:mutsel = sum(:mutsel)
		:gibbs = sum(:gibbs)
	end
end;

# ╔═╡ 3b98b80d-3141-4ecb-bb6f-d17600616862
site_subrates_plot = map(filter(!=(ref_col), step_types)) do step_type
	pearson = @with site_subrate round(cor($(ref_col), $(step_type)); sigdigits=3)
	spearman = @with site_subrate begin
		round(corspearman($(ref_col), $(step_type)); sigdigits=3)
	end
	p = @df site_subrate scatter(
		cols(ref_col), cols(step_type);
		label="",
	)
	plot!(
		xlabel="qi - $(ref_col)",
		ylabel="qi - $(step_type)",
		title="Site-specific substitution rate (scaled)\n pearson=$pearson - spearman=$spearman",
	)
end

# ╔═╡ d9256440-c490-4538-bfe2-bf860f1f7a75
md"""
Interestingly: 
- there is a very good linear correlation between $q_i$ for the Glauber, Metropolis and square-root rules
- the linear correlation is weaker with the Gibbs rule. 

However, there is still a clear monotonous dependency between the rates for Gibbs and other update rules. 

Other interesting point: the Gibbs $q_i$ clearly saturate, while this is much less true for the other update rules. 
In practice, Gibbs will not distinguish between "fast" and "very fast" evolving sites. 
"""

# ╔═╡ 343a8fa1-5375-4fce-ae1c-e06e150a42f8
plot(
	site_subrates_plot...;
	layout=grid(1,length(step_types)), size=(2400, 600), margin=15Plots.PlotMeasures.mm
)

# ╔═╡ 2b13d3f5-e4fb-4c1f-9bee-08e95641298d
md"""
# Sequence transition rates
"""

# ╔═╡ fece46af-5f51-4423-ab0a-d623c04a8e4e
md"""
For each sequence $s$ in the equilibrium sample, compute its total substitution rate

$$\mathbf{Q}(s) = \sum_{i,a} q_{ia}.$$

We scale this by the average substitution rate of the model $R$, so that the data below stores $\tilde{\mathbf{Q}}(s) = \mathbf{Q}/R$, and $\langle \tilde{\mathbf{Q}}(a) \rangle=L$. 
Remember that $R$ depends on the step type.

Below, I plot $\tilde{\mathbf{Q}}(s)$ for a set of equilibrium sequences and different step types.
"""

# ╔═╡ 5b9e01b5-78eb-4b8a-b9db-9ed81b708d91
seq_subrates = let
	df = DataFrame()
	for step_type in step_types
		df[:, Symbol(step_type)] = map(eq_sample) do s
			R = Rav_steptypes[step_type]
			CP.unscaled_total_substitution_rate(s, potts, step_type)/R
		end
	end
	sort(df, ref_col)
end;

# ╔═╡ 6070a7e8-db19-4930-9c3c-da052b4e2836
seq_subrates_plot = map(filter(!=(ref_col), step_types)) do step_type
	c = @with seq_subrates round(cor($(ref_col), $(step_type)); sigdigits=3)

	p = @df seq_subrates scatter(cols(ref_col), cols(step_type), label="cor=$c")
	
	plot!(p;
		xlabel="R - $(ref_col)",
		ylabel="R - $(step_type)",
		title="Sequence substitution rate",
	)
end

# ╔═╡ 9e6e32ae-8770-44a8-9b10-44244bc6d296
plot(
	seq_subrates_plot...;
	layout=grid(2, 2), size=(1200, 1200), bottom_margin=15mm, left_margin=15mm,
)

# ╔═╡ 5c9b5503-25d7-4cf5-a155-f71dd625eb53
md"""
# Extra plots
"""

# ╔═╡ f5a74e5a-1294-4735-91e5-0e1c3f62a471
p_rates_v_DE_scaled, p_rates_v_DE_unscaled = let 
	ΔEvals = range(-3, 3, length=1000)
	q_metro = map(E -> E > 0 ? exp(-E) : 1., ΔEvals)
	q_sqrt = map(E -> exp(-E/2), ΔEvals)
	q_glauber = map(E -> 1/(1+exp(E)), ΔEvals)
	q_mutsel = map(E -> abs(E) < 1e-8 ? 1 : E/(exp(E) - 1), ΔEvals)

	p_unscaled = plot(
		xlabel="ΔE",
		ylabel="Transition rate",
	)
	plot!(p_unscaled, ΔEvals, q_metro, label="Metropolis")
	plot!(p_unscaled, ΔEvals, q_glauber, label="Glauber")
	plot!(p_unscaled, ΔEvals, q_sqrt, label="Square-root")
	plot!(p_unscaled, ΔEvals, q_mutsel, label="Mutsel")

	p_scaled = plot(
		xlabel="ΔE",
		ylabel="Transition rate (scaled)",
	)
	plot!(p_scaled, ΔEvals, q_metro / sum(q_metro), label="Metropolis")
	plot!(p_scaled, ΔEvals, q_glauber / sum(q_glauber), label="Glauber")
	plot!(p_scaled, ΔEvals, q_sqrt / sum(q_sqrt), label="Square-root")

	p_scaled, p_unscaled
end

# ╔═╡ e9a9e905-e2bc-4a03-aced-c7ed1814d6c6
p_rates_v_DE_unscaled

# ╔═╡ Cell order:
# ╠═e99ec6ee-0354-11f0-1404-a9ef7d621089
# ╠═7fc08dcd-d7d0-4150-8b57-b40c8bcd2c14
# ╟─4ac0ebba-af8c-4d10-9c95-4b80463cfa1c
# ╠═59a19054-63b7-4d0d-aa6e-accec77a9ca9
# ╠═eaa8c67e-0365-4a08-a9b2-8459af24fc13
# ╠═c3bbf96b-f6d1-4e6d-a5e3-e40576d38ecc
# ╠═df5630de-29e7-4b99-a3df-bbbbf5362190
# ╠═b22d2ce4-ca61-484d-8d6f-0b62abdc65b3
# ╠═93eb2631-7cbc-4569-a833-9fee11d60afc
# ╠═3f67deb3-b5ba-4e07-b82d-f68c2740a0f5
# ╟─e012fede-79c6-45ca-8a7b-9c7c474a9dcf
# ╟─93348ee1-4fd6-466c-97fe-385643a4f9f2
# ╟─2a5f53bd-8e0a-4a80-b267-debd31a52266
# ╟─4cd0c312-db7f-4025-b56f-964302cf95ac
# ╟─a45eb731-0368-4ade-a05d-5908be7a8672
# ╠═5d99b491-694e-429a-aa3e-22b61dbe3eef
# ╠═992d5948-8411-4616-b4ac-c1d0027c7788
# ╠═cbc31470-b825-48dd-b57d-8caf73ed2cec
# ╟─ff61bd38-be98-40c8-baf1-8adaf77191e9
# ╠═1e8b02d9-a1b2-42f0-991c-6427600b85b5
# ╟─9ea2314f-22a8-4a8e-aca5-6637d4ce6619
# ╠═82c9f968-5313-4008-b592-bae79f97e982
# ╟─1c03adfd-c6a2-448b-b989-6792d5097d62
# ╠═4e3c5244-5efd-4785-a7d6-82b1ecb19be6
# ╠═3626f3bf-3cb5-44c0-84b5-774f70175bc8
# ╠═c66169e4-939c-498e-8cfe-8f13313527cf
# ╠═0196652c-e254-46a6-b9b7-3aaea27b442f
# ╟─56279268-bf98-406a-b375-0ce0543461a3
# ╠═ecab0616-7f44-4c37-8185-4f64844048ce
# ╟─fe834ff8-83b5-4bac-8c70-b9a0d941c83e
# ╟─5373c46f-a8c1-4559-86c3-c6fd80eecbdd
# ╟─02629ed8-7d65-4887-8e51-5fc5144467db
# ╟─4e76e087-53ff-4bfc-b136-4ea30d036170
# ╠═53e77a3a-1c38-4a6d-ab2c-23890557087a
# ╠═8e686d63-d9b5-4ac6-927c-86caccc5aef4
# ╠═3b98b80d-3141-4ecb-bb6f-d17600616862
# ╟─d9256440-c490-4538-bfe2-bf860f1f7a75
# ╠═343a8fa1-5375-4fce-ae1c-e06e150a42f8
# ╟─2b13d3f5-e4fb-4c1f-9bee-08e95641298d
# ╟─fece46af-5f51-4423-ab0a-d623c04a8e4e
# ╠═5b9e01b5-78eb-4b8a-b9db-9ed81b708d91
# ╠═6070a7e8-db19-4930-9c3c-da052b4e2836
# ╟─9e6e32ae-8770-44a8-9b10-44244bc6d296
# ╟─5c9b5503-25d7-4cf5-a155-f71dd625eb53
# ╠═f5a74e5a-1294-4735-91e5-0e1c3f62a471
# ╠═e9a9e905-e2bc-4a03-aced-c7ed1814d6c6

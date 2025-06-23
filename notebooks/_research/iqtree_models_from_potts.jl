### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 2dec9cf2-049c-11f0-13c4-c53d97f78b11
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ f93a488c-de2d-4efe-a1f0-3150ad099990
begin
	using DataFrames
	using DataFramesMeta
	using PlutoUI
	using StatsPlots
end

# ╔═╡ b17bfd42-8945-4a7c-a437-181e81753279
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ e9606b15-7d05-4651-b3df-de59605d48d7
md"""
# Idea

This uses data from the script `phylogeny/iqtree_models_from_potts.jl`. 
- Generate an equilibrium sample $S$ from a potts. 
- Take a set of sequences from $S$, with different substitution rates $R$. 
- For each sequence $s$, place it at the root of a tree and simulate evolution. The tree is balanced binary with $64$ leaves, and with a total height given in parameters (currently 0.6). 
- Infer the best `LG+I+G4` model using leaves and fixing the tree. Statistics on the  shape $\alpha$ of the Gamma distribution and on the fraction $\theta$ of invariant sites.
- I also do some analysis on the scaled variance, 
$$C = \frac{V}{\mu^2}= \frac{1+αθ}{(1-θ)α}$$
following *Maximum likelihood estimation of the heterogeneity of substitution rate among nucleotide sites*
"""

# ╔═╡ 225ca2af-99e5-43ce-be20-ada28e3a7992
md"""
### Findings

For Glauber: 
-  $\theta=0.15$ and $\alpha=0.9$ seem ok for all starting sequences
- these parameters vary little when changing the root
- the heterogeneity does not seem to depend on $R$ (consistently with the previous point), and takes values in the range $[1.25, 1.6]$.

For Sqrt: 
-  $\theta=0.05$ and $\alpha=1.25$ seem ok for all starting sequences
- Heterogeneity in range $[0.9, 1.1]$, not depending on $R$

For Gibbs
-  $\theta=0.05$ is relatively stable, but $\alpha$ varies from $<2$ to $\sim 3$ when increasing the sub. rate of the root sequence. 
- Heterogeneity is much lower than for Glauber, with the variance in substitution rate varying in the range $[0.7, 0.4]$. It is also correlated negatively with $R$.

**Note**: for clear reasons, the Gamma rate is very inappropriate for Gibbs, since the Gibbs rates saturate at a finite value. 
"""

# ╔═╡ 5daf2424-e517-4fa0-8f4f-e9e67debcf7b
mm = Plots.PlotMeasures.mm

# ╔═╡ 4696a8ff-7d49-4fa0-b34f-9cb8fd2685d2
Plots.default(; pubfig(18)...)

# ╔═╡ 46e23cc9-f1bd-4b9d-8368-a01ca9e98a5c
data_folder_base = datadir("simulated/phylogeny/iqtree_models_from_potts")

# ╔═╡ 98bd375b-49ef-4a11-aeb4-59d28cebb3dc
folder_picker = @bind data_folder Select(readdir(data_folder_base))

# ╔═╡ d07f9899-f62c-40fa-b77b-49e5bff77358
readdir(data_folder_base)

# ╔═╡ a5973144-c618-4237-b4a4-23bbcce5c3ad
data, params = let
	_dat = wload(joinpath(data_folder_base, data_folder, "output.jld2"))
	@unpack data, params = _dat
	@transform! data @byrow :α = parse_I_G4_model(:LG_I_G4_model).α
	@transform! data @byrow :θ = parse_I_G4_model(:LG_I_G4_model).θ
	data, params
end;

# ╔═╡ 0d8e4054-7921-41a6-abe8-62a1dfa11254
pα, pθ, pvar = let 
	linewidth = 3
	pα = @df data boxplot(
		:R, :α; 
		color=1, bar_width=2, label="α", linewidth,
	)
	plot!(pα;
		xlabel="",
		ylabel="α",
	)
	
	pθ = @df data boxplot(
		:R, :θ; 
		color=2, bar_width=2, label="θ", linewidth,
	)
	plot!(pθ;
		xlabel="",
		ylabel="θ",
	)

	pvar = @df data boxplot(
		:R, var_gamma.(:α, :θ);
		color=3, bar_width=2, label="Heterogeneity", linewidth,
	)
	plot!(pvar;
		xlabel="R",
		ylabel="Scaled variance",
	)

	pα, pθ, pvar
end

# ╔═╡ 1786a424-8ddf-4fb3-80dd-f73b2b46bf7d
p = plot(
	pα, pθ, pvar; 
	layout=grid(3,1), size=(900, 1200), left_margin=10mm,
	plot_title="""$(params["family"]) - $(params["step_type"]) - \
	tree height: $(round(params["total_height"]; sigdigits=3))"""
)

# ╔═╡ 6348c307-d2df-4e8d-8700-eb013f823cd1
md"""
# Utils
"""

# ╔═╡ 6044b5a1-7580-4e82-925d-43cc5b45cd46
function parse_I_G4_model(model::AbstractString)
	re = r"\+I{(.+)}\+G4{(.+)}"
	m = match(re, model)
	if isnothing(m)
		@warn "Problem with string $model"
		return (; α=missing, θ=missing)
	end
	α = parse(Float64, m.captures[2])
	θ = parse(Float64, m.captures[1])
	return (; α, θ)
end

# ╔═╡ 94467bba-cd7c-43c6-8d67-906a7ff48a32
var_gamma(α, θ) = (1+α*θ) / ((1-θ)*α)

# ╔═╡ 93d8b791-ec17-4fbf-9796-e102d6937e83


# ╔═╡ Cell order:
# ╟─e9606b15-7d05-4651-b3df-de59605d48d7
# ╟─225ca2af-99e5-43ce-be20-ada28e3a7992
# ╠═2dec9cf2-049c-11f0-13c4-c53d97f78b11
# ╠═f93a488c-de2d-4efe-a1f0-3150ad099990
# ╠═5daf2424-e517-4fa0-8f4f-e9e67debcf7b
# ╠═b17bfd42-8945-4a7c-a437-181e81753279
# ╠═4696a8ff-7d49-4fa0-b34f-9cb8fd2685d2
# ╠═46e23cc9-f1bd-4b9d-8368-a01ca9e98a5c
# ╠═98bd375b-49ef-4a11-aeb4-59d28cebb3dc
# ╠═d07f9899-f62c-40fa-b77b-49e5bff77358
# ╠═a5973144-c618-4237-b4a4-23bbcce5c3ad
# ╠═0d8e4054-7921-41a6-abe8-62a1dfa11254
# ╠═1786a424-8ddf-4fb3-80dd-f73b2b46bf7d
# ╟─6348c307-d2df-4e8d-8700-eb013f823cd1
# ╠═6044b5a1-7580-4e82-925d-43cc5b45cd46
# ╠═94467bba-cd7c-43c6-8d67-906a7ff48a32
# ╠═93d8b791-ec17-4fbf-9796-e102d6937e83

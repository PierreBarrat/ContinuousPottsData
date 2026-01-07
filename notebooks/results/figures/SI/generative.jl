### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ dec331be-ea59-11f0-8b42-59ebfb3e48bc
begin
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 59e0ea8e-5c4d-4db2-be28-e6c7a6913a49
begin
	using BioSequenceMappings
	using ContinuousPotts
	using DataFrames
	using DataFramesMeta
	using KernelDensity
	using Interpolations
	using MultivariateStats
	using PlutoUI
	using PottsEvolver
	using StatsBase
	using StatsPlots
end

# ╔═╡ abf0295e-ab6a-4925-be57-b1380e18a861
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ d4b2c2d3-6e98-46a1-ba22-0789909c28d9
PlutoUI.TableOfContents()

# ╔═╡ 6042391a-e651-4a01-8820-a7a21ceddd7a
Plots.default(;pubfig(20)...)

# ╔═╡ 4b9a06cd-f499-4eb7-a815-f9fe4637eea9
family = "PF00072"

# ╔═╡ fef80229-af4b-48dc-8fe4-41af07bc8238
data = wload(datadir("simulated/generative", family, "chains/data.jld2"))["data"];

# ╔═╡ 76bf7619-df3b-4e2c-bfa8-3f6ca0de9a8d
nat = read_fasta(datadir("simulated/generative", family, "chains/nat.fasta"));

# ╔═╡ 1fe67fd8-5eb2-4872-a152-c7327f400658
data.time |> unique |> sort

# ╔═╡ 96e6e819-e298-41c6-ae15-1e387f583c4a
names(data)

# ╔═╡ d56a2816-276b-451f-98b1-7a5668276931
potts = ContinuousPotts.load_model(family=(family, "potts"));

# ╔═╡ 9dd2dcbb-3cc2-4eeb-9b3d-34c5c6d61cfc
md"""
# Moments
"""

# ╔═╡ adbf8796-cb46-4329-bd7f-06a3a614419d
md"""
## Results
"""

# ╔═╡ 02449dfa-4559-4f9e-aeba-67de4f66e05b
function make_plot(subplots)
	subplots = deepcopy(subplots)
	# Plot will be 2xN matrix
	n, N = size(subplots)
	for i in 1:N, j in 1:n
		plot!(subplots[j, i]; gridalpha=0.05)
		if i != N
			plot!(subplots[j,i], xticks=nothing)
		end
		if i == 1
			current_title = subplots[j, i].subplots[1].attr[:title]
			title = if j == 1
				"Single-site - " * current_title
			elseif j == 2
				"Pairwise corr. - " * current_title
			elseif j == 3
				"PCA - " * current_title
			elseif j == 4
				"Stat. energy - " * current_title
			end
			plot!(subplots[j, i]; title)
		end
	end

	plot!(
		subplots...,
		layout=grid(N, n),
		size=(1800, 2000),
		tickfontsize=8,
		titlefontsize=13,
		margin=1Plots.PlotMeasures.mm,
		left_margin=7Plots.PlotMeasures.mm,
		dpi=200,
	)
end

# ╔═╡ a28dde2f-ca1d-471f-b69b-52c10225d9d5
md"""
## Functions
"""

# ╔═╡ 8b9a85d6-59e6-4c35-a01e-b91a77257471
function _fitting_quality(nat::Alignment, sample::Alignment; kwargs...)

    f1_nat = site_specific_frequencies(nat; as_vec=true)
    C_nat = pairwise_correlations(nat; as_mat=true)

    f1_sample = site_specific_frequencies(sample; as_vec=true)
    C_sample = pairwise_correlations(sample; as_mat=true)

    pC = plot()
    plot!([-0.2,0.2], [-0.2,0.2], line = (:black, :dash), alpha = 0.5, label="")
    scatter!(
        vec(C_nat)[1:50:end], vec(C_sample)[1:50:end];
        marker=(4, .5, stroke(0)), label="", color=1,
    )
    lims = (
        min(minimum(vec(C_nat)[1:10:end]), minimum(vec(C_sample)[1:10:end]) * 1.1),
        max(maximum(vec(C_nat)[1:10:end]), maximum(vec(C_sample)[1:10:end]) * 1.1),
    )
    plot!(; 
		lims,
		gridalpha=0.05,
		kwargs...
	 )

    pf1 = plot()
    plot!([0,1], [0,1], line = (:black, :dash), label="", alpha = 0.5)
    scatter!(
        vec(f1_nat), vec(f1_sample);
        marker=(4, stroke(0.)), label="", color=1
    )
    plot!(; 
		gridalpha=0.05,
		kwargs...
	 )

    return pf1, pC
end

# ╔═╡ 91e3149e-831e-41f8-aad7-e72d14813182
begin
	read_weights(w::AbstractVector) = w
	read_weights(w::AbstractString) = vec(readdlm(w))
end

# ╔═╡ 8823b435-ecb2-4b31-9906-f78e92fc467e
function fitting_quality(
    X::Alignment, Y::Alignment;
    weights_X = nothing, weights_Y = nothing, compute_weights=false
)
    !isnothing(weights_X) && (X.weights = _normalize(read_weights(weights_X)))
    !isnothing(weights_Y) && (Y.weights = _normalize(read_weights(weights_Y)))

    if compute_weights
        !isnothing(weights_X) && compute_weights!(X)
        !isnothing(weights_Y) && compute_weights!(Y)
    end

    return _fitting_quality(X, Y)
end

# ╔═╡ d3d5fa4d-0200-4438-b4ca-2d575e73c8b1
md"""
# PCA
"""

# ╔═╡ cf5785c2-9c23-4e77-961e-9eba2e22ae5b
md"""
## Functions
"""

# ╔═╡ e5bc52f8-df7b-4184-81fe-467e2f1c1860
"""
	pca(X::Alignment, Y::Alignment; kwargs...)

Project `Y` onto principal components of `X`. 
"""
function pca(X::Alignment, Y::Alignment; kwargs...)
    q = length(X.alphabet)
    L = size(X,1)

    X_01 = reshape(BioSequenceMappings.onehot(X).data, q*L, size(X,2))
    Y_01 = reshape(BioSequenceMappings.onehot(Y).data, q*L, size(Y,2))

    pca_components = fit(PCA, X_01, maxoutdim=2)
    proj_Y = predict(pca_components, Y_01)
    x, y = vec(proj_Y[1,:]), vec(proj_Y[2,:])
	# color by density
    k = kde((x, y))
	ik = InterpKDE(k)
	z = map(X -> pdf(ik, X[1], X[2]), zip(x, y))
	
	g = plot()
	scatter!(
		g, x, y; 
		marker_z=z, label="", marker=(:blue, 4, stroke(0)), colorbar=false
	)
    plot!(kwargs...)
    return g
end

# ╔═╡ 01e172c6-9ee8-4c2f-8419-6761dba3e5be
let
	aln = @subset(data, :model.=="potts", :time.==20).sequences[1]
	pca(nat, aln)
	# aln
end

# ╔═╡ cd2d9877-3976-40a3-8ffa-ef2a9cbad28a
md"""
# Energy
"""

# ╔═╡ 7f05783f-0b3e-456c-83b3-83e99d20d55d


# ╔═╡ 382cf0a9-4ac2-4348-a192-cd82a8c97871
palette(:default,)

# ╔═╡ a5f591f3-8d91-4afe-96cf-4b7ccb897044
function auto_bindwidth(X...; nbins=25)
    low = minimum(minimum(x) for x in X)
    high = maximum(maximum(x) for x in X)
    return (high - low) / nbins
end

# ╔═╡ 250d6c2d-3aa3-4c82-84d1-8957f58b06df
function _shared_histogram(H...; nbins=50, binwidth=auto_bindwidth(H...; nbins))
    # Find global min and max across all vectors
    hmin = minimum(minimum(h) for h in H)
    hmax = maximum(maximum(h) for h in H)
    hedges = collect(range(hmin, hmax, step=binwidth))
    hvals = (hedges[1:end-1] + hedges[2:end])/2

    # Compute histogram weights for each input vector
    weights = Vector{Vector{Union{Float64, Missing}}}(undef, length(H))
    for (idx, h) in enumerate(H)
        w = fit(Histogram, h, hedges).weights
        w = w / sum(w) / binwidth
        w = convert(Vector{Union{Float64, Missing}}, w)

        # Convert zeros to missing
        for i in 1:length(hvals)
            w[i] = (w[i] == 0 ? missing : w[i])
        end

        weights[idx] = w
    end

    return hvals, weights...
end

# ╔═╡ 082f1003-841f-4e0c-9670-ff542a0aaf8e
function energy_histogram(
    potts::PottsGraph, alignments::Alignment...;
    labels = ["" for _ in alignments], kwargs...
)
    potts = deepcopy(potts)
    PottsEvolver.set_gauge!(potts, :zero_sum)

    # Compute energies for all alignments
    energies = [map(s -> energy(s, potts), aln) for aln in alignments]

    # Get shared histogram
    Evals, weights... = _shared_histogram(energies...)

    # Plot all histograms
    p = plot()
	pal = palette(:default)
    for (i, w) in enumerate(weights)
        label = i <= length(labels) ? labels[i] : ""
        plot!(p, Evals, w; label, color=pal[i])
    end

    plot!(;yscale=:log10, legend=:bottomleft, kwargs...)

    return p
end

# ╔═╡ 35d30536-7da2-4498-84d9-0c1384177a3a
function make_subplots(model)
	subdat = @subset(data, :model.==model)
	subplots = map(eachrow(subdat)) do r
		t = round(r.time; sigdigits=2)
		aln = r.sequences
		p_f1, p_C = fitting_quality(nat, aln)
		p_pca = pca(nat, aln)
		p_E = energy_histogram(potts, nat, aln; labels=["nat", "gen"])
		plot!(p_f1, title="t=$t")
		plot!(p_C, title="t=$t")
		plot!(p_pca, title="t=$t")
		plot!(p_E, title="t=$t")
		p_f1, p_C, p_pca, p_E
	end
	subplots = collect(Iterators.flatten(subplots))
	subplots = reshape(subplots, 4, :)
end

# ╔═╡ 3fe1d7d6-429b-4e3f-ab9d-548f17cd57fd
moments_subplots_potts = make_subplots("potts");

# ╔═╡ 3e3aaf42-545c-4c53-851e-f78fc5b2f66d
let
	p = make_plot(moments_subplots_potts)
	# savefig(p, plotsdir("article/SI/$(family)_generative_potts.pdf"))
	savefig(p, plotsdir("article/SI/$(family)_generative_potts.png"))
end

# ╔═╡ eec87dc4-2833-416f-bcba-6c7462199ac0
moments_subplots_profile = make_subplots("profile");

# ╔═╡ 33cad75d-e52b-4f69-9a05-312d04da08c4
let
	p = make_plot(moments_subplots_profile)
	# savefig(p, plotsdir("article/SI/$(family)_generative_profile.pdf"))
	savefig(p, plotsdir("article/SI/$(family)_generative_profile.png"))
end

# ╔═╡ ba420b75-1b57-429e-9b26-11188ff2b587
moments_subplots_alisim = make_subplots("LG+G4");

# ╔═╡ d760fc70-7711-4336-9326-a7c808686ae4
let
	p = make_plot(moments_subplots_alisim)
	# savefig(p, plotsdir("article/SI/$(family)_generative_alisim.pdf"))
	savefig(p, plotsdir("article/SI/$(family)_generative_alisim.png"))
end

# ╔═╡ 85a3717a-3512-46d7-95b6-1f26ddd49137
let
	aln = @subset(data, :model.=="LG+G4", :time.==1.0).sequences[1]
	energy_histogram(potts, nat, aln; labels=["nat", "generated"])
end

# ╔═╡ Cell order:
# ╠═dec331be-ea59-11f0-8b42-59ebfb3e48bc
# ╠═59e0ea8e-5c4d-4db2-be28-e6c7a6913a49
# ╠═d4b2c2d3-6e98-46a1-ba22-0789909c28d9
# ╠═abf0295e-ab6a-4925-be57-b1380e18a861
# ╠═6042391a-e651-4a01-8820-a7a21ceddd7a
# ╠═4b9a06cd-f499-4eb7-a815-f9fe4637eea9
# ╠═fef80229-af4b-48dc-8fe4-41af07bc8238
# ╠═76bf7619-df3b-4e2c-bfa8-3f6ca0de9a8d
# ╠═1fe67fd8-5eb2-4872-a152-c7327f400658
# ╠═96e6e819-e298-41c6-ae15-1e387f583c4a
# ╠═d56a2816-276b-451f-98b1-7a5668276931
# ╟─9dd2dcbb-3cc2-4eeb-9b3d-34c5c6d61cfc
# ╟─adbf8796-cb46-4329-bd7f-06a3a614419d
# ╠═3fe1d7d6-429b-4e3f-ab9d-548f17cd57fd
# ╠═eec87dc4-2833-416f-bcba-6c7462199ac0
# ╠═ba420b75-1b57-429e-9b26-11188ff2b587
# ╠═35d30536-7da2-4498-84d9-0c1384177a3a
# ╠═02449dfa-4559-4f9e-aeba-67de4f66e05b
# ╠═3e3aaf42-545c-4c53-851e-f78fc5b2f66d
# ╠═33cad75d-e52b-4f69-9a05-312d04da08c4
# ╠═d760fc70-7711-4336-9326-a7c808686ae4
# ╟─a28dde2f-ca1d-471f-b69b-52c10225d9d5
# ╠═8b9a85d6-59e6-4c35-a01e-b91a77257471
# ╠═8823b435-ecb2-4b31-9906-f78e92fc467e
# ╠═91e3149e-831e-41f8-aad7-e72d14813182
# ╟─d3d5fa4d-0200-4438-b4ca-2d575e73c8b1
# ╟─cf5785c2-9c23-4e77-961e-9eba2e22ae5b
# ╠═01e172c6-9ee8-4c2f-8419-6761dba3e5be
# ╠═e5bc52f8-df7b-4184-81fe-467e2f1c1860
# ╟─cd2d9877-3976-40a3-8ffa-ef2a9cbad28a
# ╠═85a3717a-3512-46d7-95b6-1f26ddd49137
# ╠═082f1003-841f-4e0c-9670-ff542a0aaf8e
# ╠═7f05783f-0b3e-456c-83b3-83e99d20d55d
# ╠═382cf0a9-4ac2-4348-a192-cd82a8c97871
# ╠═250d6c2d-3aa3-4c82-84d1-8957f58b06df
# ╠═a5f591f3-8d91-4afe-96cf-4b7ccb897044

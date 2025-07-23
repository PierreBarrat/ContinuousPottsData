### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ cdff7bce-5672-11f0-324b-915ba9edd1d6
begin
	using DrWatson
	quickactivate(@__DIR__)
end

# ╔═╡ d3f63c6d-0c63-42fa-b2e0-71f66ec55c87
begin
	using Revise
	using BioSequenceMappings
	using Distributions
	using Glob
	using PottsEvolver
	using StatsBase
	using StatsPlots
	using TreeTools
end

# ╔═╡ 39bea5f3-ddec-4cb9-ade8-a2b71bb866de
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ c91bf80c-9a26-49c6-8022-225016c0d908
Plots.default(; pubfig(18)...)

# ╔═╡ b1890bb3-39cd-4f85-8a81-ca1a2f88f1f9
family = "PF00072"

# ╔═╡ f04edfd8-ac06-4878-99d7-4f9afd03dcc2
L = 112

# ╔═╡ 81be7d98-fcc9-4c7e-b876-2ca8442eb430
folder = datadir("simulated/tests/test_alisim_vs_pottsevolver_subrate")

# ╔═╡ 5500eaee-816f-4847-aea0-b447d4854a40
subfolders = let
	function parse_time(f)
		parse(Float64, split(f, "=")[2])
	end
	subfolders = glob([r"time="], folder)
	Dict(parse_time(f) => f for f in subfolders)
end

# ╔═╡ 7d2fd337-ffe5-4437-91fc-81ca9493a156
time_values = sort(collect(keys(subfolders)))

# ╔═╡ a2e90869-b168-4940-8ad2-e1c27603905a


# ╔═╡ b49d97b4-5b51-4ead-8202-512b0885cb66


# ╔═╡ 2f64f1f5-3256-46bd-bb5c-50ffa9db9a5f


# ╔═╡ 460d12b0-4130-4de4-bef6-2ccddf6ab99a
root_labels = ["low-rate", "med-rate", "high-rate"]

# ╔═╡ 69f9e80b-124d-4d53-840f-00a32f2a3c8f


# ╔═╡ 392018fa-fc6f-439a-9306-e59a8aa73e6c


# ╔═╡ c863375a-0b43-413a-a7dc-cc6902cc76b4
begin
	function get_counts(X::AbstractVector{Int})
		counts = countmap(X)
		i, j = extrema(X)
		nvals = collect(i:j)
		counts = map(nvals) do i
			get(counts, i, 0)
		end
		counts = counts / sum(counts)
		return nvals, counts
	end
	function get_counts(X)
		get_counts(convert(Vector{Int}, X))
	end
end

# ╔═╡ ad1e7ca2-e56e-499b-9316-d78de5bb257c
function poisson_plot(time, aln_alisim, aln_potts; kwargs...)
	p = plot()
	# alisim
	pwh_alisim = pairwise_hamming(aln_alisim; normalize=false)
	nvals, counts = get_counts(pwh_alisim)
	scatter!(nvals, counts; color=:green, label="alisim")
	# potts
	pwh_potts = Dict(
		n => pairwise_hamming(aln_potts[n]; normalize=false) for n in keys(aln_potts)
	)
	pal = palette(:bluesreds, length(root_labels))
	for (i, n) in enumerate(root_labels)
		nvals, counts = get_counts(pwh_potts[n])
		scatter!(nvals, counts; color=pal[i], label="potts - $n")
	end

	expected = Poisson(time*L)
	plot!(nvals, pdf.(expected, nvals), line=(:black, :dash), label="")

	plot!(; kwargs...)
	return p
end

# ╔═╡ 099d14d6-7327-48b1-b712-6b32670487c4
poisson_plots = map(time_values) do time
	folder = subfolders[time]
	tree = read_tree(joinpath(folder, "tree.nwk"))

	aln_alisim = read_fasta(joinpath(folder, "alisim.fa"))
	aln_potts = Dict(
		n => read_fasta(joinpath(folder, "aln_$(n).fasta")) for n in root_labels
	)

	poisson_plot(time, aln_alisim, aln_potts; title="time=$time")
end

# ╔═╡ b21989f6-f1b4-41fa-8bfb-d6ea6a944209
plot(
	poisson_plots...;
	layout=grid(3,2),
	size=(1200, 1800)
)

# ╔═╡ ae39da35-401b-480d-aace-e3d9b3f96db0
get_counts(pwh_alisim)

# ╔═╡ 2b46abe0-af0a-499d-89f9-87ff4249f924
convert(Vector{Int}, pwh_alisim)

# ╔═╡ Cell order:
# ╠═cdff7bce-5672-11f0-324b-915ba9edd1d6
# ╠═d3f63c6d-0c63-42fa-b2e0-71f66ec55c87
# ╠═39bea5f3-ddec-4cb9-ade8-a2b71bb866de
# ╠═c91bf80c-9a26-49c6-8022-225016c0d908
# ╠═b1890bb3-39cd-4f85-8a81-ca1a2f88f1f9
# ╠═f04edfd8-ac06-4878-99d7-4f9afd03dcc2
# ╠═81be7d98-fcc9-4c7e-b876-2ca8442eb430
# ╠═5500eaee-816f-4847-aea0-b447d4854a40
# ╠═7d2fd337-ffe5-4437-91fc-81ca9493a156
# ╠═a2e90869-b168-4940-8ad2-e1c27603905a
# ╠═099d14d6-7327-48b1-b712-6b32670487c4
# ╠═b21989f6-f1b4-41fa-8bfb-d6ea6a944209
# ╠═b49d97b4-5b51-4ead-8202-512b0885cb66
# ╠═2f64f1f5-3256-46bd-bb5c-50ffa9db9a5f
# ╠═460d12b0-4130-4de4-bef6-2ccddf6ab99a
# ╠═69f9e80b-124d-4d53-840f-00a32f2a3c8f
# ╠═392018fa-fc6f-439a-9306-e59a8aa73e6c
# ╠═ad1e7ca2-e56e-499b-9316-d78de5bb257c
# ╠═c863375a-0b43-413a-a7dc-cc6902cc76b4
# ╠═ae39da35-401b-480d-aace-e3d9b3f96db0
# ╠═2b46abe0-af0a-499d-89f9-87ff4249f924

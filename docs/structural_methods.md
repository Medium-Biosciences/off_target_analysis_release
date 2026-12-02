# Structural method sources

## TM-align

Run the packaged coordinate crops with TM-align 20210520 using `analysis/tm_align.py`. The command verifies both length normalizations and the number of aligned residues against the reported records. The data attribution and crop manifest are linked from the [data guide](data.md). [TM-align](https://zhanggroup.org/TM-align/)

## FoldDisco

The experiment used the [upstream FoldDisco repository](https://github.com/steineggerlab/folddisco) at revision `3e193e37633ab88e91d14dcb44ac029dd0d12cae` with the [final completion patch](../analysis/structural/folddisco_completion.patch) and [Cargo.lock](../analysis/structural/Cargo.lock). The upstream code and patch use GPL-3.0. [License](licenses/FoldDisco-GPL-3.0.txt)

The [structural protocol](../data/source/structural_protocol.json) records the bin counts, geometric tolerances and completion settings. Query residues are offered with amino-acid-independent matching. The reported score divides the match fraction by 1 + (Cα+Cβ RMSD / 2 Å)². [FoldDisco metric implementation](../analysis/structural/folddisco_metrics.py)

The packaged analysis recalculates scores from the reported match counts and RMSDs and repeats the statistics from archived library-wide comparisons. A fresh completion search additionally needs the prepared mixed PDB/AlphaFold target library, normalized cognate residue maps and the experimental query crops reconstructed from the protocol. The full native search has not been run from this public checkout.

## dMaSIF

The score uses the fixed upstream dMaSIF-search checkpoint `dMaSIF_search_3layer_12A_16dim`. Its SHA-256 and the experimental query catalog are in the [structural protocol](../data/source/structural_protocol.json). The upstream code and checkpoint are obtained from the original project under its own terms. [dMaSIF](https://github.com/FreyrS/dMaSIF)

The [registration code](../analysis/structural/dmasif_registration.py) computes placements from sampled coordinates, normals and normalized descriptors. The replay recalculates the background statistics using the full saved scores and checks named placements from their matched samples. A new whole-library run additionally needs the prepared AlphaFold crops under both confidence policies and regenerated descriptor arrays. The full descriptor inference and registration search have not been run from this public checkout.

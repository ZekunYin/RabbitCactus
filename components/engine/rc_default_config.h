#ifndef RC_ENGINE_DEFAULT_CONFIG_H_
#define RC_ENGINE_DEFAULT_CONFIG_H_

namespace rc_engine {

/*
 * Exact default `cactus_progressive_config.xml` matching upstream Progressive Cactus (`94b1d5b6`).
 * Every element and attribute is preserved 100% verbatim so `rabbit-cactus` runs standalone
 * with zero Python / external XML dependencies while matching stock Cactus bit-for-bit.
 */
inline constexpr const char *kDefaultCactusProgressiveConfigXml = R"RCXML(<cactusWorkflowConfig distanceToAddToRootAlignment="0.1">
	<constants defaultMemory="mediumMemory" defaultOverlargeMemory="mediumMemory" defaultCpu="1" defaultOverlargeCpu="1">
		<defines littleMemory="2000000000" mediumMemory="3500000000" bigMemory="5000000000"/>
		<divergences useDefault="0"
			     upweightAncestorDistances="1"
			     one="0.05" two="0.10" three="0.15" four="0.20" five="0.25"
			     />
	</constants>
	<preprocessor memory="littleMemory" preprocessJob="cutHeaders" cutBefore="" cutAfter=" &#9;" active="1"/>
	<preprocessor memory="littleMemory" preprocessJob="checkUniqueHeaders" checkAssemblyHub="1" active="1"/>
	<preprocessor unmask="0" memory="mediumMemory" preprocessJob="red" redOpts="-cap 99.8 -sketch 1" active="1"/>
	<preprocessor unmask="0" memory="mediumMemory" preprocessJob="fastan" fastanOpts="" fastanPrefilterOpts="-m 20000 -b 0.75" active="0"/>
	<preprocessor unmask="0" chunkSize="10000000" proportionToSample="0.2" memory="littleMemory" preprocessJob="lastzRepeatMask" minPeriod="50" lastzOpts="--step=3 --ambiguous=iupac,100,100 --ungapped --queryhsplimit=keep,nowarn:1500" gpu="0" active="0"/>
	<preprocessor unmask="1" memory="littleMemory" preprocessJob="dna-brnn" dna-brnnOpts="-A" active="0" action="softmask" cpu="2" minLength="100000"/>
	<blast chunkSize="90000000"
	       bigChunkSize="6000000000"
	       overlapSize="10000"
	       mapper="lastz"
	       leftAlign="canonical"
	       minimap2_params="-x asm20"
	       fastga_params="-pafs -M"
	       fastga_fill="1"
	       fastga_stats="1"
	       fastga_minlength="50000"
	       minimumSequenceLengthForBlast="30"
	       compressFiles="1"
	       filterByIdentity="0"
	       identityRatio="3"
	       minimumDistance="0.01"
	       gpu="0"
	       lastzMemory="littleMemory"
	       chainContigGroupSize="10000000"
	       chainSplitMinSize="1000000000"
	       chainMaxGapLength="1000000"
	       chainGapOpen="5000"
	       chainGapExtend="1"
	       chainTrimFraction="1.0"
	       pafTrimIdentity="0.35"
	       minPrimaryChainScore="10000"
	       trimIngroups="1"
	       trimOutgroups="1"
	       trimMinSize="100"
	       trimFlanking="100"
	       trimOutgroupFlanking="2000"
	       outputSecondaryAlignments="0"
	       dechunkBatchSize="333"
	       pickIngroupPrimaryAlignmentsSeparatelyToOutgroups="1"
	       multifurcationPairSecondaries="1"
	       includeRootAsOutgroup="1"
	       bigGenomeChunkScale="2"
	       >
		<lastzArguments
				one="--step=2 --ambiguous=iupac,100,100 --ydrop=3000 --notransition --queryhspbest=300000"
				two="--step=5 --ambiguous=iupac,100,100 --ydrop=3000 --queryhspbest=300000"
				three="--step=4 --ambiguous=iupac,100,100 --ydrop=3500 --hspthresh=2800 --queryhspbest=300000"
				four="--step=3 --ambiguous=iupac,100,100 --ydrop=3500 --hspthresh=2600 --gappedthresh=2800 --queryhspbest=300000"
				five="--step=2 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2400 --gappedthresh=2600 --queryhspbest=300000"
				default="--step=1 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000"
		/>
		<lastzWalltime
				one="350"
				two="1400"
				three="1650"
				four="2000"
				five="2800"
				default="4300"
		/>
		<kegalignArguments
				one="--step=2 --ambiguous=iupac,100,100 --ydrop=3000 --notransition"
				two="--step=5 --ambiguous=iupac,100,100 --ydrop=3000"
				three="--step=4 --ambiguous=iupac,100,100 --ydrop=3500 --hspthresh=2800"
				four="--step=3 --ambiguous=iupac,100,100 --ydrop=3500 --hspthresh=2600 --gappedthresh=2800"
				five="--step=2 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2400 --gappedthresh=2600"
				default="--step=1 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2200 --gappedthresh=2400"
		/>
		<unmask
				threshold="0.20"
				threshold_bp="100"
				min_length="20000"
				action="none"
		/>
	</blast>
	<setup makeEventHeadersAlphaNumeric="0"/>
	<caf
		 deannealingRounds="2 32 256"
		 trim="3"
		 blockTrim="5"
		 minimumBlockDegree="2"
		 minimumNumberOfSpecies="1"
		 minimumIngroupDegree="1"
		 minimumOutgroupDegree="0"
		 minimumTreeCoverage="0.0"
		 alignmentFilter="filterSecondariesByMultipleSequences"
		 secondaryAlignmentFilter=""
		 maxAdjacencyComponentSizeRatio="50"
		 minLengthForChromosome="1000000"
		 proportionOfUnalignedBasesForNewChromosome="0.95"
		 maximumMedianSequenceLengthBetweenLinkedEnds="100000"
		 removeRecoverableChains="unequalNumberOfIngroupCopies"
		 maxRecoverableChainsIterations="10"
		 maxRecoverableChainLength="500000"
		 minimumBlockDegreeToCheckSupport="-1"
		 minimumBlockHomologySupport="0.05"
		 writeInputAlignmentsTo=""
		 >
		<annealingRounds
				one="2048"
				two="1024"
				three="1024"
				four="512"
				five="512"
				default="256"
		/>
	</caf>
	<bar
		runBar="1"
		bandingLimit="1000000"
		baseAligner="pecan"
		pangenomeBaseAligner="abpoa"
		deepAligner="pecan"
		deepAlignerDivergence="0"
		minimumBlockDegree="2"
		minimumIngroupDegree="1"
		minimumOutgroupDegree="0"
		minimumNumberOfSpecies="1"
		poaOrientation="auto"
		poaReferenceEvent=""
	>
		<pecan
			spanningTrees="5"
			gapGamma="0.0"
			matchGamma="0.2"
			useBanding="1"
			splitMatrixBiggerThanThis="3000"
			anchorMatrixBiggerThanThis="500"
			repeatMaskMatrixBiggerThanThis="500"
			diagonalExpansion="20"
			constraintDiagonalTrim="14"
			alignAmbiguityCharacters="1"
			useProgressiveMerging="1"
			pruneOutStubAlignments="1"
			useMumAnchors="1"
			recursiveMums="1"
			anchorMethod="seed"
			seedHspThreshold="2000"
		/>
		<poa
			partialOrderAlignmentWindow="10000"
			partialOrderAlignmentWindowBigGenome="5000"
			partialOrderAlignmentWindowBigGenomeThreshold="15000000000"
			partialOrderAlignmentMaskFilter="-1"
			partialOrderAlignmentBandConstant="1000"
			partialOrderAlignmentBandFraction="0.1"
			partialOrderAlignmentSubMatrix="91 -114 -61 -123 -100 -114 100 -125 -61 -100 -61 -125 100 -114 -100 -123 -61 -114 91 -100 -100 -100 -100 -100 100"
			partialOrderAlignmentGapOpenPenalty1="400"
			partialOrderAlignmentGapExtensionPenalty1="30"
			partialOrderAlignmentGapOpenPenalty2="1200"
			partialOrderAlignmentGapExtensionPenalty2="1"
			partialOrderAlignmentTrainedGapOpen2Factor="3"
			partialOrderAlignmentTrainedGapExtension2Factor="30"
			partialOrderAlignmentDisableSeeding="1"
			partialOrderAlignmentMinimizerK="15"
			partialOrderAlignmentMinimizerW="5"
			partialOrderAlignmentMinimizerMinW="500"
			partialOrderAlignmentProgressiveMode="1"
			partialOrderAlignmentProgressiveMaxRows="5000"
			partialOrderAlignmentProgressiveMaxLengthDiff="1.0"
		/>
		<minipoa
			minipoaWindow="10000"
			minipoaMaskFilter="-1"
			minipoaBandConstant="1000"
			minipoaBandFraction="0.1"
			minipoaAdaptiveBand="0"
			minipoaDisableSeeding="1"
			minipoaMinimizerK="19"
			minipoaMinimizerW="10"
			minipoaAnchorWindow="0"
			minipoaSubMatrix=""
			minipoaGapOpenPenalty="400"
			minipoaGapExtensionPenalty="30"
			minipoaGapOpenPenalty2="1200"
			minipoaGapExtensionPenalty2="1"
			minipoaProgressiveMode="1"
			minipoaProgressiveMaxRows="5000"
		/>
	</bar>
	<reference
		matchingAlgorithm="edmonds"
		reference="reference"
		useSimulatedAnnealing="1"
		theta="0.000001"
		phi="1.0"
		maxWalkForCalculatingZ="100000"
		permutations="10"
		ignoreUnalignedGaps="1"
		wiggle="0.9999"
		numberOfNs="10"
		minNumberOfSequencesToSupportAdjacency="1"
		minimumNestedBasesToBreakAdjacency="3000000"
		maximumChainBasesToBreakAdjacency="5000"
		makeScaffolds="1"
	>
	</reference>
	<check runCheck="0"></check>
	<hal buildHal="1" buildFasta="1" hdf5Codec="deflate"></hal>
	<graphmap assemblyName="_MINIGRAPH_" dotHaplotypes="1"/>
	<multi_cactus>
		<outgroup
			strategy="greedyPreference"
			threshold="0"
			ancestor_quality_fraction="0.75"
			max_num_outgroups="3"
			extra_chrom_outgroups="-1"
			clade_discount="0.3"
			overlap_penalty="2"
		/>
		<decomposition
			default_internal_node_prefix="Anc"
			default_branch_len="1"
			default_branch_len_pangenome="0.15"
		/>
	</multi_cactus>
	<consolidated
		 retain_pages="auto"
		 memory_retain_multiple="2"
		 transparent_huge_pages="1"
		 retain_pages_release_pct="80"
		 memory_coefficient_gb="175"
		 memory_input_exponent="0.30"
		 pecan_memory_base_gb="12"
		 pecan_memory_sequence_gb="4"
		 pecan_memory_paf_gb="80"
		 walltime_coefficient_secs="400"
		 walltime_banded_coefficient_secs="550"
		 walltime_banded_exponent="0.35"
		 walltime_banding_threshold="100000"
		 og_size_scale_pct="75"
	>
	</consolidated>
	<consolidated2></consolidated2>
</cactusWorkflowConfig>
)RCXML";

} // namespace rc_engine

#endif /* RC_ENGINE_DEFAULT_CONFIG_H_ */

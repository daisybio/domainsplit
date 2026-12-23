/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { softwareVersionsToYAML      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { INIT_DOMAINSPLIT_DB         } from '../modules/local/init_domainsplit_db/main.nf'
include { PARSE_SWISSPROT             } from '../modules/local/parse_swissprot/main.nf'
include { COLLECT_DDI_DATA; externalSourceWanted; ppidmComputed; ppidmInputUrls } from '../subworkflows/local/collect_ddi_data/main.nf'
include { EXPORT_UNION_FAMILIES       } from '../modules/local/export_union_families/main.nf'
include { EXPORT_SPLIT_DDIS           } from '../modules/local/export_split_ddis/main.nf'
include { INGEST_SPLITS               } from '../subworkflows/local/ingest_splits/main.nf'
include { INSERT_EXTERNAL_SOURCES     } from '../modules/local/insert_external_sources/main.nf'
include { PRUNE_UNREPRESENTED_DDIS    } from '../modules/local/prune_unrepresented_ddis/main.nf'
include { FETCH_STRING_LINKS          } from '../modules/local/fetch_string_links/main.nf'
include { REPORT_DDI_ATTRITION        } from '../modules/local/report_ddi_attrition/main.nf'
include { WRITE_RUN_MANIFEST          } from '../modules/local/write_run_manifest/main.nf'
include { REPORT_SPLIT_QC             } from '../modules/local/report_split_qc/main.nf'
include { generate_domain_embeddings  } from '../modules/local/domain_embeddings/main.nf'
include { ENRICH_DDI_DATABASE         } from '../subworkflows/local/enrich_ddi_database/main.nf'
include { BUILD_EXTERNAL_TEST         } from '../modules/local/build_external_test/main.nf'
include { SUBSET_SPLIT_DB             } from '../modules/local/subset_split_db/main.nf'

// The imported splitting pipeline (git submodule, pinned in .gitmodules), plus
// the three data-prep processes we drive ourselves so the Pfam fetch happens
// exactly once, over the union of every family this run touches.
include { PPI_SPLITTING               } from '../subworkflows/external/ppi-splitting/main.nf'
include { FETCH_DOMAIN_META           } from '../subworkflows/external/ppi-splitting/processes/data_prep.nf'
include { GET_LENGTHS                 } from '../subworkflows/external/ppi-splitting/processes/data_prep.nf'
include { SUBSET_FETCHED_DATA         } from '../subworkflows/external/ppi-splitting/processes/data_prep.nf'
include { EXPORT_FROZEN_SPLITS ; VERIFY_FROZEN_BUNDLE ; VERIFY_FROZEN_SPLITS ; CHECK_FROZEN_DB } from '../modules/local/frozen_splits/main.nf'

// AF inclusion
include { ENRICH_STRUCTURAL           } from '../subworkflows/local/enrich_structural/main.nf'
include { SCAN_AF_METADATA ; BUILD_AF_METADATA } from '../modules/local/structural/build_af_metadata/main.nf'
include { ANNOTATE_DDI                } from '../subworkflows/local/annotate_ddi/main.nf'
include { BUILD_AF3_QUEUE             } from '../modules/local/structural/build_af3_queue/main.nf'
include { STRUCTURE_COVERAGE_BALANCE  } from '../modules/local/structural/structure_coverage_balance/main.nf'
include { EXPORT_DDI_METADATA         } from '../modules/local/export_metadata/export_ddi_metadata/main.nf'
include { EXPORT_DOMAIN_METADATA      } from '../modules/local/export_metadata/export_domain_metadata/main.nf'
include { FETCH_INTERPRO_METADATA     } from '../modules/local/export_metadata/fetch_interpro_metadata/main.nf'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SPLITTING STRATEGIES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    One row per positive split. `negsets` maps ppi-splitting's negative-set name
    to the output directory the resulting databases land in -- that mapping lives
    here and nowhere else, because only this file knows which dataset row asked
    for which negative set. Every row splits the *same* 3did positives; the rows
    differ in how, and in what the negatives look like.

      random           naive baseline: random split, uniform negatives.
      minimal_leakage  ILP split, ILP negatives; the main product.
      external_test    same as minimal_leakage but with no internal test set --
                       its test split is BUILD_EXTERNAL_TEST's external DDIs,
                       whose family pairs are in no other split (see §2 of the plan);
                       their families and proteins may be in train/validation.

    `ilp_candidates` is the ILP sampler restricted to the candidate network of
    Pfam pairs tested together often but never reported interacting, so it yields
    high-replication non-interacting (HRNI) instances -- hence the `_hrni` directories. It needs
    ppi-splitting's comma-separated `negative_sampling_method` fan-out, which the
    pinned submodule has (`parseNegsets` in its main.nf), so both ILP rows produce
    two negative sets on one positive split, `random` produces three, and the
    run yields 7 method directories / 26 split databases.
----------------------------------------------------------------------------*/

// A function, not a script-level `def` variable: those are locals of the script's
// own run method and are not reliably visible from inside a workflow body.
def splitRows() {
    return [
        [
            id            : 'random',
            split_method  : 'random',
            // `random_ilp`/`random_hrni` share this positive split and the ILP
            // sampler, so the candidate pool is their only difference: they
            // separate the HRNI effect from the family-disjoint split effect
            // (DATASET_AUDIT.md F9). `uniform` stays first so a single-negset
            // run keeps the naive baseline.
            negsets       : ['uniform': 'random', 'ilp': 'random_ilp', 'ilp_candidates': 'random_hrni'],
            internal_test : true,
        ],
        [
            id            : 'minimal_leakage',
            split_method  : 'ilp',
            negsets       : ['ilp': 'minimal_leakage', 'ilp_candidates': 'minimal_leakage_hrni'],
            internal_test : true,
        ],
        [
            id            : 'external_test',
            split_method  : 'ilp',
            negsets       : ['ilp': 'external_test', 'ilp_candidates': 'external_test_hrni'],
            internal_test : false,
        ],
    ]
}

// The negative sets a row actually produces on this run. Normally all of them;
// with `params.ppi_splitting_multi_negset` off, each row keeps only its *first*
// negative set and the `_hrni` directories are not produced. That does not make
// ppi-splitting's `--split_only` reachable: its embedded-caller contract needs
// non-empty partition/node_mapping and an "ilp"-only negative method, while these
// rows carry empty ones and the random row samples random/uniform.
def activeNegsets(row) {
    // `.toString().toBoolean()`, not the raw param: a CLI `--ppi_splitting_multi_negset
    // false` arrives as the *String* "false", and every non-empty String is truthy in
    // Groovy -- so testing the param directly would silently keep both negative sets on
    // exactly the run that asked for one. It mattered less when the default was `false`
    // (turning it *on* passes "true", which is truthy by luck); now that the default is
    // `true`, turning it off is the operation that has to work.
    def multi = params.ppi_splitting_multi_negset.toString().toBoolean()
    return multi ? row.negsets.keySet() as List : [row.negsets.keySet().first()]
}

// ppi-splitting labels its splits train/val/test_balanced/test_realistic; this is
// the one place they are renamed to the names domainsplit publishes. The two test
// labels are renamed because they read as one test set at two class ratios, and
// they are not: `test_realistic` is always drawn by the uniform sampler at 1:10,
// while `test_balanced` is drawn at 1:1 by *the negative set's own sampler* --
// the bias-matched ILP for `ilp`/`ilp_candidates`, the uniform sampler for
// `uniform` (ppi-splitting's subworkflows/sample_negatives.nf routes on the
// negative set). So the 1:1 name depends on the negative set: `random`'s two
// test sets really are one sampler at two ratios, the ILP rows' are not.
// Measured on the 2026-09 run: 8,616 of 8,625 `minimal_leakage` 1:1 negatives
// are absent from its 1:10 pool. DATASET_AUDIT.md F1.
//
// Renamed here, in the workflow, rather than in the ingest scripts: only this
// file knows which negative set produced a CSV, and the ingest scripts and
// SUBSET_SPLIT_DB must agree on the names exactly.
def publishedSplit(negset, label) {
    if (label == 'val') {
        return 'validation'
    }
    if (label == 'test_realistic') {
        return 'test_uniform_1_10'
    }
    if (label == 'test_balanced') {
        if (negset in ['ilp', 'ilp_candidates']) {
            return 'test_matched_1_1'
        }
        if (negset == 'uniform') {
            return 'test_uniform_1_1'
        }
        error("no published name for ${label} of negative set ${negset}: add its sampler to publishedSplit()")
    }
    return label
}

// The published split names of one (row, negative set). A row with no internal
// test set contributes train/validation here and gets its `test` from
// BUILD_EXTERNAL_TEST. SUBSET_SPLIT_DB selects `ddi_split_membership` rows by
// these names, so they must come from publishedSplit().
def splitsOf(row, negset) {
    def labels = row.internal_test ? ['train', 'val', 'test_balanced', 'test_realistic'] : ['train', 'val']
    return labels.collect { label -> publishedSplit(negset, label) }
}

// The comma-list params whose empty value is an off-switch. Nextflow 26
// parses `--x ''` as the String "true" (older parsers: Boolean true), which
// would otherwise surface as an "unknown method/model/source 'true'" error.
// `--x=` passes a real empty string.
def rejectBareFlag(name) {
    def v = params[name]
    if (v instanceof Boolean || v.toString() == 'true') {
        error("--${name} arrived as '${v}': Nextflow parses `--${name} ''` as a bare flag. To pass an empty value (off), write `--${name}=` or set it in a -params-file.")
    }
}

// Params a frozen split bundle depends on: a `--frozen_splits` run must use the
// values the bundle was exported with. Seed and universe decide the instances and
// splits; the external sources decide the family union FETCH_DOMAIN_META covered.
def frozenParamKeys() {
    ['seed', 'instance_tier', 'instance_tiers', 'swissprot_taxon_ids', 'drop_homomer_ddi',
     'ppi_splitting_multi_negset', 'external_test_sources', 'external_test_balance', 'ppidm_classes',
     'ddi_examples_target', 'ddi_examples_pool_factor', 'ppidm_alpha', 'ppidm_weight_iterations',
     'ppidm_source_weights', 'ppidm_score_threshold', 'ppidm_hippie_min_score', 'ppidm_string_min_score',
     'ppidm_intact_min_miscore', 'ppidm_biogrid_min_pubs', 'ppidm_string_taxa', 'ppidm_tsv', 'hippie_min_score',
     'split_train_fraction', 'split_val_fraction', 'split_test_fraction']
}

// Comparable string form: a list and its comma-joined string, and `a,b` vs
// `a, b`, give the same value.
def frozenParamValue(v) {
    if (v == null) {
        return null
    }
    def items = v instanceof List ? v*.toString() : v.toString().tokenize(',')
    return items*.trim().findAll { x -> x }.join(',')
}

def frozenParams() {
    frozenParamKeys().collectEntries { k -> [(k): frozenParamValue(params[k])] }
}

// The (method, split) pairs INGEST_SPLITS receives from ppi-splitting on this
// configuration: the same rule as family_splits below (an external row brings
// only train/validation; its test comes from BUILD_EXTERNAL_TEST).
def ingestedSplits() {
    splitRows().collectMany { row ->
        activeNegsets(row).collectMany { negset ->
            splitsOf(row, negset).collect { split -> "${row.negsets[negset]}/${split}".toString() }
        }
    }.toSorted()
}

// --frozen_splits <dir>: [dir: Path, manifest: Map], or null. Checked at launch:
// the bundle's params and (method, split) set must match this run; file
// integrity and the positive population are checked by VERIFY_FROZEN_SPLITS.
def frozenBundle() {
    if (!params.frozen_splits) {
        return null
    }
    rejectBareFlag('frozen_splits')
    def dir = file(params.frozen_splits, checkIfExists: true)
    def mf = dir.resolve('bundle_manifest.json')
    if (!mf.exists()) {
        error("--frozen_splits ${dir}: no bundle_manifest.json (pass the published frozen_splits/ directory)")
    }
    def manifest = new groovy.json.JsonSlurper().parse(mf.toFile())
    if (manifest.format != 3) {
        error("--frozen_splits ${dir}: bundle format ${manifest.format}, this pipeline reads 3; re-export it")
    }
    def diff = frozenParamKeys().findAll { k ->
        !manifest.params.containsKey(k) || manifest.params[k] != frozenParamValue(params[k])
    }
    if (diff) {
        error("--frozen_splits ${dir} was exported with different params: " +
            diff.collect { k -> "${k}=${manifest.params[k]} (this run: ${params[k]})" }.join(', '))
    }
    def frozen_set = manifest.family.collect { e -> "${e.method}/${e.split}".toString() }.toSorted()
    if (frozen_set != ingestedSplits()) {
        error("--frozen_splits ${dir} holds ${frozen_set}, this configuration ingests ${ingestedSplits()}")
    }
    return [dir: dir, manifest: manifest]
}

// AF3 job roots scanned by BUILD_AF_METADATA, absolute (they are read in place).
def afInferredDirs() {
    rejectBareFlag('af_inferred_dirs')
    def dirs = (params.af_inferred_dirs ?: '').toString().tokenize(',')*.trim().findAll { d -> d }
    dirs.collect { d ->
        def f = file(d)
        if (!f.isDirectory()) {
            error("--af_inferred_dirs: ${d} is not a directory")
        }
        f.toAbsolutePath().toString()
    }
}

// Methods ENRICH_STRUCTURAL / ANNOTATE_DDI slice and score. 'all' = every
// method this run publishes; '' (`--structure_data_methods=`) = structure off. Anything else must name
// published methods: an unknown name would score nothing, silently.
def structureMethods(all_methods) {
    def wanted = params.structure_data_methods.toString().tokenize(',')*.trim().findAll { m -> m }
    if (wanted == ['all']) {
        return all_methods
    }
    def unknown = wanted - all_methods
    if (unknown) {
        error("--structure_data_methods names ${unknown.join(', ')}, which this run does not publish (methods: ${all_methods.join(', ')}; or 'all', or `--structure_data_methods=` for no structure).")
    }
    return wanted
}

// Every per-dataset override ppi-splitting reads out of `meta`. Mirrors
// buildDatasetsChannel() in its main.nf: the keys are fixed, and mutating the
// map downstream would break every join() in there, all of which key on the
// whole map.
// A CLI `--drop_homomer_ddi false` arrives as the String "false", which is truthy.
def dropHomomer() {
    return params.drop_homomer_ddi.toString().toBoolean()
}

def metaOf(row) {
    def negsets = activeNegsets(row)
    def meta = [
        id                       : row.id,
        embedding_model          : params.embedding_model,
        cdhit_identity           : params.cdhit_identity,
        cdhit_wordsize           : params.cdhit_wordsize,
        split_method             : row.split_method,
        edge_weight              : params.edge_weight,
        kahip_k                  : params.kahip_k,
        ilp_kahip_k              : params.ilp_kahip_k,
        train_split              : row.internal_test ? params.split_train_fraction : (1.0 - params.split_val_fraction),
        val_split                : params.split_val_fraction,
        test_split               : row.internal_test ? params.split_test_fraction : 0.0,
        ilp_epsilon              : params.ilp_epsilon,
        ilp_max_sec              : params.ilp_max_sec,
        negative_sampling_method : negsets.join(','),
        neg_ilp_time_limit       : params.neg_ilp_time_limit,
        neg_ilp_lambda_degree    : params.neg_ilp_lambda_degree,
        neg_ilp_lambda_taxon_pair: params.neg_ilp_lambda_taxon_pair,
        neg_ilp_lambda_self_loop : params.neg_ilp_lambda_self_loop,
        neg_ilp_lambda_jaccard   : params.neg_ilp_lambda_jaccard,
        neg_ilp_pool_factor      : params.neg_ilp_pool_factor,
    ]
    // Upstream sets this key only when true, so other rows' task hashes stay put.
    // It also zeroes the self-loop weight itself: ADR 0015.
    return dropHomomer() ? meta + [no_self_pairs: true] : meta
}

// `git` output for the manifest, or a note why there is none: a run launched
// from a release tarball has no .git, and that must not fail a finished run.
def gitOut(dir, List args) {
    try {
        def proc = (['git', '-C', dir.toString()] + args).execute()
        proc.waitFor()
        return proc.exitValue() == 0 ? proc.text.trim() : "unavailable (git exit ${proc.exitValue()})"
    } catch (Exception e) {
        return "unavailable (${e.class.simpleName})"
    }
}

// Everything the manifest knows on the Groovy side; WRITE_RUN_MANIFEST adds the
// input hashes, URL headers and per-split counts. Params are stringified except
// scalars and lists, since a Path or GString has no stable JSON form.
def jsonScalar(v) {
    return (v == null || v instanceof Number || v instanceof Boolean) ? v : v.toString()
}

def manifestUrls(uniprot_dats) {
    // Only the URLs this run reads: the manifest HEADs each one, and a request
    // to a source the run never uses (Negatome, when not selected) is a request
    // that can only fail.
    def ppidm = ppidmComputed()
    def unused = [
        url_negatome           : !externalSourceWanted('negatome'),
        url_pfam_regions       : params.pfam_regions as boolean,
        url_hippie             : !(ppidm || externalSourceWanted('single_domain_ppi')),
        url_biogrid_mitab      : !ppidm,
        url_intact_mitab       : !ppidm,
        url_sifts_chain_uniprot: !ppidm,
        url_3did_flat          : !ppidm,
    ]
    def urls = params.findAll { k, v -> k.toString().startsWith('url_') && v && !unused[k.toString()] }
        .collectEntries { k, v -> [(k.toString()): v.toString()] }
    uniprot_dats.eachWithIndex { u, i -> urls["uniprot_dat_" + i] = u.toString() }
    // PPIDM's inputs that are not `url_*` params (the all-species UniProt flat
    // file and the per-organism STRING files); duplicates of the above are
    // harmless, the manifest HEADs each key once.
    if (ppidm) {
        ppidmInputUrls().eachWithIndex { u, i -> urls["ppidm_input_" + i] = u.toString() }
    }
    return urls
}

def manifestBase(uniprot_dats) {
    def submodule = "${projectDir}/subworkflows/external/ppi-splitting"
    return groovy.json.JsonOutput.toJson([
        params        : params.collectEntries { k, v -> [(k.toString()): v instanceof Collection ? v.collect { x -> jsonScalar(x) } : jsonScalar(v)] },
        urls          : manifestUrls(uniprot_dats),
        domainsplit   : [commit: gitOut(projectDir, ['rev-parse', 'HEAD']),
                         // Empty when the tracked tree is clean; a moved submodule pin shows here too.
                         modified: gitOut(projectDir, ['status', '--porcelain', '--untracked-files=no']),
                         revision: workflow.revision],
        ppi_splitting : [commit: gitOut(submodule, ['rev-parse', 'HEAD'])],
        nextflow      : [version: nextflow.version.toString(), session_id: workflow.sessionId.toString(),
                         run_name: workflow.runName, start: workflow.start.toString(),
                         profile: workflow.profile, container_engine: workflow.containerEngine],
        split_rows    : splitRows().collect { row -> row + [active_negsets: activeNegsets(row)] },
    ])
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DOMAINSPLIT {
main:
    ch_versions = Channel.empty()

    //
    // One knob, three derived values, and every failure mode here is silence.
    //
    // `instance_tier` is the protein universe. It decides which UniProt flat
    // files are downloaded (`uniprot_dat_urls`), which taxa survive parsing
    // (`swissprot_taxon_ids`) and which strata FETCH_DOMAIN_META may sample
    // (`instance_tiers`, ppi-splitting's vocabulary). Those three are derived in
    // nextflow.config -- not here -- because FETCH_DOMAIN_META lives in the
    // read-only submodule and reads `params.instance_tiers` straight out of its
    // own script block, and `params` is read-only by the time a workflow body
    // runs.
    //
    // What is left here is the checking. Each guard exists because the failure it
    // catches otherwise produces a green run with fewer families and nothing
    // saying why. Checked before the first task is submitted, so it costs nothing.
    //
    def tier = params.instance_tier.toString()

    if (tier == 'all_species_any_review_status') {
        error("""--instance_tier all_species_any_review_status is not implemented.

It needs the full TrEMBL flat file (uniprot_trembl.dat.gz, 110 GB, ~250M entries),
which FETCH_DOMAIN_META cannot hold: it parses the protein universe into an in-memory
dict. Implementing it requires a cached accession -> (taxon, reviewed, byte offset)
index and offset-seek sequence retrieval.

See https://github.com/daisybio/domainsplit/issues/4
Use all_species_reviewed or human_any_review_status.""")
    }
    // The retired vocabulary, mapped rather than aliased. `any` used to mean "four
    // strata over a Swiss-Prot universe", i.e. the new `all_species_reviewed` --
    // NOT `all_species_any_review_status`. Aliasing it would silently change the
    // universe of a working invocation, so it is an error with the mapping instead.
    if (tier in ['human_only', 'any']) {
        error("--instance_tier '${tier}' is the retired vocabulary. 'human_only' is now 'human_reviewed'; 'any' is now 'all_species_reviewed' (it meant a Swiss-Prot universe over every species -- NOT 'all_species_any_review_status', which adds TrEMBL and is unimplemented).")
    }
    if (!params.instance_tiers) {
        error("--instance_tier '${tier}' is not a known protein universe. One of: human_reviewed, all_species_reviewed, human_any_review_status, all_species_any_review_status (unimplemented, see daisybio/domainsplit#4).")
    }

    ['structure_data_methods', 'embedding_models_domainbench', 'external_test_sources', 'swissprot_taxon_ids'].each { name ->
        rejectBareFlag(name)
    }

    def taxa = params.swissprot_taxon_ids.toString().trim()
    def uniprot_dats = (params.uniprot_dat_urls instanceof List ? params.uniprot_dat_urls : params.uniprot_dat_urls.toString().tokenize(','))
        .collect { u -> u.toString().trim() }
        .findAll { u -> u }

    if (!uniprot_dats) {
        error("--uniprot_dat_urls resolved to nothing for --instance_tier ${tier}. Pass a comma-separated list of UniProt flat files, Swiss-Prot first.")
    }
    if (tier.startsWith('human_') && taxa && !(taxa.tokenize(',').collect { t -> t.trim() }.contains('9606'))) {
        error("--instance_tier ${tier} samples human instances, but --swissprot_taxon_ids is '${taxa}', which does not include 9606 -- the universe would contain no human protein and every family would end with zero instances. Add 9606, or use an all_species_* tier.")
    }
    // An unreviewed stratum that can never fill looks exactly like a successful run
    // with fewer families. The authoritative check is upstream's, against the
    // *parsed* universe; this one exists only to catch the derived-default case
    // before a 4.7 GB regions stream, so it fires only when the file list is
    // *provably* reviewed-only -- every entry named `uniprot_sprot*`, UniProt's
    // own Swiss-Prot filenames. A locally-named file it cannot classify passes
    // here and is judged upstream on its contents, which is the check that can
    // actually be right.
    def reviewed_only = uniprot_dats.every { u -> u.toLowerCase() ==~ /.*uniprot_sprot.*/ }
    if (tier.endsWith('_any_review_status') && reviewed_only) {
        error("--instance_tier ${tier} asks for an unreviewed stratum, but every resolved --uniprot_dat_urls entry is a Swiss-Prot flat file:\n  ${uniprot_dats.join('\n  ')}\nAn unreviewed stratum that can never fill produces a green run with fewer families and nothing saying why. Add the matching uniprot_trembl_*.dat.gz.")
    }
    // FETCH_DOMAIN_META (ppi-splitting) derives its taxon filter from the tier names
    // alone, so an all_species_* tier samples instances from every species whatever
    // this says, and ingest_instances.py then aborts on the first excluded one --
    // after the fetch and the ILP. Refuse up front until upstream takes a taxon list.
    if (tier.startsWith('all_species_') && taxa) {
        error("--instance_tier ${tier} with --swissprot_taxon_ids '${taxa}' is not supported: ppi-splitting's FETCH_DOMAIN_META cannot narrow instance sampling to a taxon list, so instances from other species would be sampled and INGEST_INSTANCES would abort. Drop --swissprot_taxon_ids, or use a human_* tier.")
    }

    // The whole derivation on one line of the run log. Four values that must
    // agree, three of them invisible because they are derived -- so a run whose
    // family count surprises someone six months later can be diagnosed from its
    // log rather than from a guess about which defaults were in effect.
    log.info "protein universe: instance_tier=${tier} -> tiers=${params.instance_tiers}, taxa=${taxa ?: 'all species'}, ${uniprot_dats.size()} UniProt flat file(s): ${uniprot_dats.collect { u -> file(u).name }.join(', ')}"

    // ppi-splitting run modes that domainsplit's three dataset rows and its
    // ingest cannot handle: ADR 0015.
    ['robustness_test', 'precomputed_split', 'bias_only', 'split_only', 'no_self_pairs'].each { flag ->
        if (params[flag].toString().toBoolean()) {
            error("--${flag} is a ppi-splitting option domainsplit does not support (ADR 0015). Drop it; use --drop_homomer_ddi to remove self pairs.")
        }
    }
    def overridden_seeds = ['split_seed', 'sampling_seed', 'training_seed', 'bias_seed'].findAll { key ->
        params[key].toString() != params.seed.toString()
    }
    if (overridden_seeds) {
        error("--${overridden_seeds.join(', --')} differ from --seed; domainsplit derives all four from --seed (ADR 0015). Set --seed instead.")
    }
    // Trailing newline: with -ansi-log false, Nextflow 26 runs consecutive log.info messages together.
    log.info "ppi-splitting seeds: split=${params.split_seed} sampling=${params.sampling_seed} training=${params.training_seed} bias=${params.bias_seed}\n"
    // cooccurrence=yes: every row's files map passed to PPI_SPLITTING carries the fetch's cooccurrence.tsv.
    splitRows().each { row ->
        def meta = metaOf(row)
        log.info "ppi-splitting row ${row.id}: no_self_pairs=${meta.no_self_pairs ?: 'absent'} self_loop=${meta.neg_ilp_lambda_self_loop} jaccard=${meta.neg_ilp_lambda_jaccard} cooccurrence=yes\n"
    }

    input_pfam2go = file(params.url_pfam2go)

    //
    // One pass over the UniProt flat files, five consumers. See the
    // `uniprot_dat_urls` comment in nextflow.config for why this is a parse of
    // static FTP files rather than two REST stream queries.
    //
    // The fifth consumer is FETCH_DOMAIN_META, which needs them as the protein
    // universe -- handed the raw files rather than a PARSE_SWISSPROT output,
    // because it needs sequences and taxa for every accession Pfam might name,
    // which is a superset of what the enrichment outputs carry.
    //
    PARSE_SWISSPROT(
        uniprot_dats.collect { u -> file(u) },
        params.swissprot_taxon_ids,
    )
    ch_versions = ch_versions.mix(PARSE_SWISSPROT.out.versions)

    input_uniprot_go_terms  = PARSE_SWISSPROT.out.go_terms
    input_uniprot_sequences = PARSE_SWISSPROT.out.sequences
    input_swissprot_pfam    = PARSE_SWISSPROT.out.pfam_tsv
    // Entry -> STRING id for every species the taxon filter admits, replacing the
    // per-organism idmapping download INSERT_PPI used to take.
    input_string_map        = PARSE_SWISSPROT.out.string_map

    empty_db = INIT_DOMAINSPLIT_DB().domainsplit_db

    def frozen = frozenBundle()

    //
    // 3did into the database; every other source parsed to a normalized TSV.
    //
    COLLECT_DDI_DATA(
        empty_db,
        params.url_3did,
        params.url_negatome,
        input_swissprot_pfam,
        params.url_hippie,
        params.ppidm_tsv,
        params.negative_ppi_parquet,
        !frozen && splitRows().any { row -> 'ilp_candidates' in activeNegsets(row) },
    )

    domainsplit_db_ddi = COLLECT_DDI_DATA.out.domainsplit_db
    external_ddis      = COLLECT_DDI_DATA.out.external_ddis

    //
    // ONE Pfam fetch, over the union of 3did and external-source families.
    //
    // External families need instances too -- BUILD_EXTERNAL_TEST represents
    // their DDIs as instance pairs, and domain_protein_map has to cover them --
    // but they must not enter the split population, so the fetched data is
    // subset back to 3did families before it reaches PPI_SPLITTING. Otherwise
    // BLAST would run all-vs-all over instances of families that are never split.
    //
    families = EXPORT_UNION_FAMILIES(domainsplit_db_ddi, external_ddis).families

    // Release-wide Pfam reference files are run-global params on ppi-splitting's
    // side; resolve them the same way DATA_PREP_DDI does.
    clans_ch = params.pfam_clans
        ? channel.value(file(params.pfam_clans, checkIfExists: true))
        : channel.value([])
    regions_ch = params.pfam_regions
        ? channel.value(file(params.pfam_regions, checkIfExists: true))
        : channel.value(file(params.url_pfam_regions))
    // The protein universe. The same flat files PARSE_SWISSPROT reads, handed over
    // raw: FETCH_DOMAIN_META needs a sequence, a taxon and a review flag for every
    // accession Pfam might name, which is wider than any of the parsed outputs.
    // A list, Swiss-Prot first -- the upstream parser takes the first writer on a
    // duplicate accession, and the reviewed record is the one to keep.
    sprot_ch = channel.value(uniprot_dats.collect { u -> file(u) })
    cache_dir = params.cache_dir ? file(params.cache_dir).toAbsolutePath().toString() : ''
    if (cache_dir && !file(cache_dir).exists()) {
        log.warn "--cache_dir ${cache_dir} does not exist yet; it will be created."
    }

    // A frozen run takes FETCH_DOMAIN_META's outputs (the sampled instances) and
    // the splits from the bundle instead of drawing them again.
    if (frozen) {
        log.info "--frozen_splits ${frozen.dir}: FETCH_DOMAIN_META and PPI_SPLITTING are skipped; instances and splits come from the bundle."
        // Nothing reads a bundle file before VERIFY_FROZEN_BUNDLE has hashed them all.
        def bundle_ok = VERIFY_FROZEN_BUNDLE(frozen.dir).ok
        def bundled = { name ->
            bundle_ok.map { _ok -> tuple([id: 'union'], frozen.dir.resolve(frozen.manifest.fetch[name])) }.first()
        }
        fetched_sequences    = bundled.call('sequences.fasta')
        fetched_species      = bundled.call('species.tsv')
        fetched_instances    = bundled.call('instances.tsv')
        fetched_cooccurrence = bundled.call('cooccurrence.tsv')
        fetched_dropped      = bundled.call('dropped_families.tsv')
    }
    else {
        fetched = FETCH_DOMAIN_META(
            families.map { fams -> tuple([id: 'union'], fams) },
            clans_ch,
            regions_ch,
            sprot_ch,
        )
        fetched_sequences    = fetched.sequences
        fetched_species      = fetched.species
        fetched_instances    = fetched.instances
        fetched_cooccurrence = fetched.cooccurrence
        fetched_dropped      = fetched.dropped_families
    }

    // The families Pfam had nothing usable for, one row per family with a
    // `reason` column. Taken from the channel, never read back from the
    // published path. Two reasons and they are not interchangeable:
    // `no_eligible_instances` is a consequence of `instance_tier`, which defaults
    // to `human_reviewed`, so it can fire in bulk and would bury the
    // other -- `not_in_pfam` is a fact about Pfam, and a mistyped or retired
    // accession arrives as it. So they are counted apart and only
    // `not_in_pfam` warns.
    //
    // Note this is *our* fetch's report, not PPI_SPLITTING.out.dropped_families:
    // that one carries the synthetic [id: '_shared'] meta (which matches no
    // dataset, so join()ing it against a per-dataset channel silently drops the
    // branch) and is empty here anyway, because every dataset row supplies
    // precomputed `domain_instances` and DATA_PREP_DDI never fetches. Nothing
    // may block on either of them: a run that drops nothing still emits the
    // header-only file.
    dropped_families = fetched_dropped.map { _meta, f -> f }
    dropped_families
        .map { f -> f.readLines().drop(1).findAll { line -> line.trim() }.countBy { line -> line.tokenize('\t')[-1] } }
        .subscribe { counts ->
            def total = counts.values().sum() ?: 0
            if (total) {
                log.info "FETCH_DOMAIN_META dropped ${total} families: ${counts.sort().collect { r, n -> "${r}=${n}" }.join(', ')} (see dropped_families.tsv; their DDIs leave the database in PRUNE_UNREPRESENTED_DDIS)"
            }
            def pfam_facts = counts.findAll { reason, _n -> reason == 'not_in_pfam' }
            if (pfam_facts) {
                log.warn "${pfam_facts.collect { r, n -> "${n} families ${r}" }.join(', ')} -- these are not an instance_tier effect. Check for mistyped or retired accessions in the requested family set."
            }
        }

    union_sequences = fetched_sequences.map { _meta, f -> f }
    union_species   = fetched_species.map   { _meta, f -> f }
    union_instances = fetched_instances.map { _meta, f -> f }

    // The split population: 3did positives only, restricted to families that
    // actually resolved to instances. Under `instance_tier = human_reviewed` a
    // family with no human Swiss-Prot region ends with none, and its DDIs leave
    // the database later, in PRUNE_UNREPRESENTED_DDIS.
    split_ddis = EXPORT_SPLIT_DDIS(domainsplit_db_ddi, union_instances, '3did').ddis

    if (frozen) {
        // The bundle's splits, released to INGEST_SPLITS only once
        // VERIFY_FROZEN_SPLITS has checked the bundle and that this run's
        // positive population is the frozen one.
        def verified = VERIFY_FROZEN_SPLITS(frozen.dir, split_ddis).ok
        def fromBundle = { level ->
            channel.fromList(frozen.manifest[level].collect { e -> tuple(e.method, e.split, frozen.dir.resolve(e.path)) })
                .combine(verified)
                .map { method, split, csv, _ok -> tuple(method, split, csv) }
        }
        family_splits   = fromBundle.call('family')
        instance_splits = fromBundle.call('instance')
    }
    else {
        union_lengths = GET_LENGTHS(fetched_sequences).map { _meta, f -> f }
        // GO annotations come from ppi-splitting's own PFAM2GO step, not from here.
        subset = SUBSET_FETCHED_DATA(
            split_ddis.map { ddis -> tuple([id: '3did'], ddis) },
            union_sequences,
            channel.value([]),
            union_species,
            union_lengths,
            union_instances,
        )

        //
        // Splitting + negative sampling, three dataset rows over one shared
        // positive set and one shared precomputed data prep.
        //
        candidate_network = COLLECT_DDI_DATA.out.candidate_network

        datasets_ch = channel.fromList(splitRows())
            .combine(split_ddis)
            .combine(subset.sequences.map { _meta, f -> f })
            .combine(subset.species.map   { _meta, f -> f })
            .combine(subset.instances.map { _meta, f -> f })
            .combine(fetched_cooccurrence.map { _meta, f -> f })
            .combine(candidate_network)
            .map { row, ppis, sequences, species, instances, cooccurrence, candidates ->
                // A candidate network is passed only to rows that actually ask for
                // the `ilp_candidates` negative set; supplying it otherwise makes
                // ppi-splitting warn and ignore it. An absent optional file is [],
                // never null -- null blows up staging.
                def wants_candidates = 'ilp_candidates' in activeNegsets(row)
                def files = [
                    ppis             : ppis,
                    sequences        : sequences,
                    go_annotations   : [],
                    species          : species,
                    domain_instances : instances,
                    cooccurrence     : cooccurrence,
                    blast_results    : [],
                    candidate_network: wants_candidates ? candidates : [],
                    partition        : [],
                    node_mapping     : [],
                ]
                tuple(metaOf(row), files)
            }

        ppi = PPI_SPLITTING(datasets_ch)

        // (meta, negset, label, csv) -> (method, split, csv). `test_balanced` /
        // `test_realistic` of the external_test row are empty files (its test
        // fraction is 0) and are dropped here.
        def negsetMethod = splitRows().collectEntries { row -> [(row.id): row.negsets] }
        def internalTest = splitRows().collectEntries { row -> [(row.id): row.internal_test] }

        family_splits = ppi.labelled
            .filter { meta, _negset, label, _csv -> internalTest[meta.id] || !label.startsWith('test') }
            .map    { meta, negset, label, csv -> tuple(negsetMethod[meta.id][negset], publishedSplit(negset, label), csv) }
        instance_splits = ppi.labelled_inst
            .filter { meta, _negset, label, _csv -> internalTest[meta.id] || !label.startsWith('test') }
            .map    { meta, negset, label, csv -> tuple(negsetMethod[meta.id][negset], publishedSplit(negset, label), csv) }

    }

    //
    // Ingest, then the external sources, then prune -- in that order.
    //
    // The order is the insert-rule contract in bin/ddi_db_utils.py: 3did and the
    // sampled negatives own their pairs, so they must be in the database before
    // any external row is offered. INGEST_SAMPLED_NEGATIVES fails the run if it
    // finds an external source already holding a pair, so a mis-wire here is
    // loud rather than silent.
    //
    ingested = INGEST_SPLITS(
        domainsplit_db_ddi,
        union_instances,
        union_sequences,
        family_splits,
        instance_splits,
    )

    inserted = INSERT_EXTERNAL_SOURCES(ingested.domainsplit_db, external_ddis)
    pruned   = PRUNE_UNREPRESENTED_DDIS(inserted.domainsplit_db)

    domainsplit_db = pruned.domainsplit_db

    //
    // STRING links for every species in the database.
    //
    // Placed here because the `protein` table is final by this point -- ingest
    // created the rows, the prune removed the DDIs but not the proteins -- and
    // ENRICH_DDI_DATABASE, the consumer, runs after BUILD_EXTERNAL_TEST below.
    //
    // The taxon list is derived from the STRING ids themselves, not from
    // `protein.taxon_id`: a STRING id is `9606.ENSP00000269305` and its prefix is
    // STRING's own species-level taxid, while UniProt's OX can be a strain-level
    // id with no STRING file behind it. Taking the prefix makes the join exact by
    // construction.
    //
    // `--url_string` short-circuits the whole thing with one explicit links file,
    // which is what `-profile test` uses to stay offline.
    //
    if (params.url_string) {
        input_string = channel.value(file(params.url_string))
        log.info "--url_string is set: using ${params.url_string} verbatim; FETCH_STRING_LINKS is skipped and only the species that file covers are enriched."
    }
    else {
        input_string = FETCH_STRING_LINKS(
            domainsplit_db,
            input_string_map,
            channel.value(cache_dir),
        ).links
        ch_versions = ch_versions.mix(FETCH_STRING_LINKS.out.versions)
    }

    //
    // Where each source's DDIs went, in one table.
    //
    // PPI_SPLITTING's own attrition waterfall begins at `split_ddis` -- so the
    // 3did DDIs that `instance_tier` stranded before the splitting
    // stage are, correctly, absent from it, and there was no published artifact
    // showing them at all. The counters existed only in three `.command.log`
    // files, which do not survive the work directory.
    //
    // Keyed on the pruned DB, so `surviving` means "in the published master".
    // Every other input is a file that is published anyway, which is what makes
    // the report reproducible from a finished run.
    //
    attrition = REPORT_DDI_ATTRITION(
        domainsplit_db,
        pruned.pruned,
        split_ddis,
        external_ddis,
        inserted.conflicts,
        COLLECT_DDI_DATA.out.offered_counts,
        '3did',
    )

    //
    // The external test set: DDIs from PPIDM / single_domain_ppi / negatome,
    // none of which can have appeared in any split of any set. Written as the
    // `test` split of every external_test method directory.
    //
    // Deliberately *before* enrichment. BUILD_EXTERNAL_TEST clones the master,
    // and enrichment only ever grows it -- protein sequences, GO terms and the
    // STRING network -- so cloning first is the smaller copy. (It used to be a
    // far larger win: enrichment wrote per-residue embedding blobs that were
    // ~99% of the file. Those are gone, published as HDF5 instead, and the
    // ordering is now merely the cheaper one rather than the only tolerable one.)
    //
    // Safe because the two write disjoint tables and the read sets do not move:
    // this step reads `domain_domain_interaction`, `domain` and
    // `domain_protein_map` WHERE instance_id IS NOT NULL, and writes only
    // `ddi_split_membership`. Enrichment writes `protein`, `protein_go_terms`,
    // `domain_go_terms` and `protein_protein_interaction` and now touches
    // `domain_protein_map` not at all -- INSERT_DOMAIN_PROTEIN_MAPPING went with
    // the embedding columns. Sampling is seeded per DDI, so the membership rows
    // come out the same.
    //
    // It must stay *after* PRUNE_UNREPRESENTED_DDIS: ddi_split_membership.ddi_id
    // is ON DELETE CASCADE, so writing membership before the prune would lose
    // rows to it.
    //
    def external_methods = splitRows()
        .findAll { row -> !row.internal_test }
        .collectMany { row -> activeNegsets(row).collect { negset -> row.negsets[negset] } }

    external = BUILD_EXTERNAL_TEST(
        domainsplit_db,
        external_methods,
        'test',
    )

    //
    // Domain embeddings, published as one HDF5 per model rather than stored.
    //
    // Keyed on the *pruned* database, not the enriched one, so this whole branch
    // runs concurrently with enrichment. Same style of ordering invariant as
    // BUILD_EXTERNAL_TEST above: the export needs only the `(domain.id,
    // instance_id)` pairs of `domain_protein_map`, and nothing downstream of the
    // prune adds or removes a `domain` or a `domain_protein_map` row --
    // BUILD_EXTERNAL_TEST writes only `ddi_split_membership`, and with
    // INSERT_DOMAIN_PROTEIN_MAPPING deleted enrichment writes neither table.
    // SUBSET_SPLIT_DB copies `domain.id` verbatim and the prune deletes without
    // renumbering, so those pairs are exactly the ones in every published split
    // database of this run.
    //
    // The FASTA is ppi-splitting's `sequences.fasta` itself: it already holds the
    // cut domain sequences keyed by instance id, which is the key the export
    // needs, so nothing re-derives it.
    //
    generate_domain_embeddings(
        union_sequences,
        domainsplit_db,
        input_uniprot_sequences,
        cache_dir,
    )

    //
    // Enrichment, on the master database, before any subsetting.
    //
    ENRICH_DDI_DATABASE(
        external.domainsplit_db,
        input_pfam2go,
        input_uniprot_sequences,
        input_uniprot_go_terms,
        input_string,
        input_string_map,
    )

    enriched_db = ENRICH_DDI_DATABASE.out.domainsplit_db

    // Every normal run exports its splits, so any run can be frozen later with
    // --frozen_splits <outdir>/frozen_splits. Here rather than next to
    // PPI_SPLITTING: the bundle records the final master's fingerprints.
    if (!frozen && params.export_frozen_splits.toString().toBoolean()) {
        def specsAndFiles = { ch ->
            ch.toSortedList { a, b -> "${a[0]}/${a[1]}" <=> "${b[0]}/${b[1]}" }
                .map { items -> [items.collect { m, sp, _f -> [m, sp] }, items.collect { _m, _sp, f -> f }] }
        }
        def fam  = specsAndFiles.call(family_splits)
        def inst = specsAndFiles.call(instance_splits)
        EXPORT_FROZEN_SPLITS(
            fetched_sequences.mix(fetched_species, fetched_instances, fetched_cooccurrence, fetched_dropped)
                .map { _meta, f -> f }.collect(),
            split_ddis,
            fam.map { specs, _files -> specs },
            fam.map { _specs, files -> files },
            inst.map { specs, _files -> specs },
            inst.map { _specs, files -> files },
            groovy.json.JsonOutput.toJson(frozenParams()),
            enriched_db,
        )
        ch_versions = ch_versions.mix(EXPORT_FROZEN_SPLITS.out.versions)
    }

    // A frozen run releases its master to structure and the split databases only
    // once CHECK_FROZEN_DB has matched its membership and protein sequences to
    // the frozen run's: otherwise AF3 work done for that run would be applied to
    // a different dataset. WRITE_RUN_MANIFEST waits on it too, so a rejected
    // master leaves no fresh manifest.
    if (frozen) {
        release_db = enriched_db
            .combine(CHECK_FROZEN_DB(frozen.dir, enriched_db).ok)
            .map { db, _ok -> db }
    }
    else {
        release_db = enriched_db
    }

    def subset_targets = splitRows().collectMany { row ->
        activeNegsets(row).collectMany { negset ->
            def method = row.negsets[negset]
            def splits = row.internal_test ? splitsOf(row, negset) : splitsOf(row, negset) + ['test']
            splits.collect { split -> [method: method, split: split] }
        }
    }

    //
    // Structure, on the master, before any subsetting: slice each instance pair
    // out of its AF3 complex (ENRICH_STRUCTURAL -> structures.h5,
    // has_structure), then score it under each method's own train-split contact
    // potential (ANNOTATE_DDI -> z_score, ddi_interaction_confirmed). Off with
    // `--structure_data_methods=` (a bare `''` parses as "true"), in which case af_metadata is never opened.
    //
    def structure_methods = structureMethods(subset_targets*.method.unique())
    if (structure_methods) {
        // af_metadata is always rebuilt from its sources (BUILD_AF_METADATA):
        // deduplicated, downloaded before inferred, fingerprinted. Any
        // combination of the three inputs may be given.
        def af_dirs     = afInferredDirs()
        def af_manifest = params.af_downloaded_manifest ? file(params.af_downloaded_manifest, checkIfExists: true) : []
        def af_manual   = params.af_metadata ? file(params.af_metadata, checkIfExists: true) : []
        if (!af_manifest && !af_manual && !af_dirs) {
            error("Structure is on (--structure_data_methods ${params.structure_data_methods}) but no AF model source is set: give --af_downloaded_manifest, --af_inferred_dirs and/or --af_metadata, or turn structure off with --structure_data_methods=")
        }
        SCAN_AF_METADATA(af_manifest, af_manual, af_dirs)
        BUILD_AF_METADATA(af_manifest, af_manual, af_dirs, SCAN_AF_METADATA.out.digest)
        af_metadata_csv = BUILD_AF_METADATA.out.af_metadata
        af_manifest_files = BUILD_AF_METADATA.out.af_metadata.mix(SCAN_AF_METADATA.out.inventory, SCAN_AF_METADATA.out.report)
        ch_versions = ch_versions.mix(BUILD_AF_METADATA.out.versions)
        ENRICH_STRUCTURAL(
            release_db,
            af_metadata_csv,
            structure_methods.join(','),
        )
        // Queue from the unmasked master: the guard below must not hide a model.
        BUILD_AF3_QUEUE(
            ENRICH_STRUCTURAL.out.domainsplit_db,
            af_metadata_csv,
            ENRICH_STRUCTURAL.out.af3_to_model,
            structure_methods.join(','),
        )
        ANNOTATE_DDI(
            ENRICH_STRUCTURAL.out.domainsplit_db,
            ENRICH_STRUCTURAL.out.structures,
            structure_methods,
        )
        // After scoring, so the contact potential keeps every train positive.
        STRUCTURE_COVERAGE_BALANCE(ANNOTATE_DDI.out.domainsplit_db)
        scored_db = STRUCTURE_COVERAGE_BALANCE.out.dbstruct
        structure_summaries = BUILD_AF3_QUEUE.out.counts.mix(STRUCTURE_COVERAGE_BALANCE.out.summary)
        ch_versions = ch_versions.mix(ENRICH_STRUCTURAL.out.versions, ANNOTATE_DDI.out.versions,
            BUILD_AF3_QUEUE.out.versions, STRUCTURE_COVERAGE_BALANCE.out.versions)
    }
    else {
        scored_db = release_db
        af_manifest_files = channel.empty()
        structure_summaries = channel.empty()
        log.info "--structure_data_methods is empty: no structures are sliced or scored, and every has_structure stays 0."
    }

    //
    // Enrichment metadata for domainbenchmark, one directory per method
    // (metadata/<method>/): the coverage guard masks per (method, split), and
    // domainbenchmark reads one metadata directory for every database it gets.
    //
    interpro_summary = channel.empty()
    if (params.domain_metadata.toString().toBoolean()) {
        def interpro_tsv = []
        if (params.interpro_metadata.toString().toBoolean()) {
            FETCH_INTERPRO_METADATA(release_db, cache_dir, params.interpro_release ?: '')
            interpro_tsv = FETCH_INTERPRO_METADATA.out.tsv
            interpro_summary = FETCH_INTERPRO_METADATA.out.summary
            ch_versions = ch_versions.mix(FETCH_INTERPRO_METADATA.out.versions)
        }
        EXPORT_DOMAIN_METADATA(release_db, interpro_tsv)
        ch_versions = ch_versions.mix(EXPORT_DOMAIN_METADATA.out.versions)
    }
    if (params.ddi_metadata.toString().toBoolean()) {
        // Header-only files without structure, so metadata/<method>/ stays complete.
        EXPORT_DDI_METADATA(scored_db, structure_methods ? ENRICH_STRUCTURAL.out.structures : [])
        ch_versions = ch_versions.mix(EXPORT_DDI_METADATA.out.versions)
    }

    //
    // One database per (method, split). SUBSET_SPLIT_DB creates each output and
    // pulls the surviving rows out of the master read-only -- it does not clone
    // and delete, so a split's file costs only the rows it keeps.
    //

    split_dbs = SUBSET_SPLIT_DB(
        channel.fromList(subset_targets).combine(scored_db)
    )

    //
    // Split QC on the master, which holds every method's membership rows. The
    // family-disjointness check covers every method the ILP split, derived from
    // splitRows() so a new ILP row is checked without touching this.
    //
    def ilp_methods = splitRows()
        .findAll { row -> row.split_method == 'ilp' }
        .collectMany { row -> activeNegsets(row).collect { negset -> row.negsets[negset] } }
    REPORT_SPLIT_QC(
        scored_db,
        ilp_methods.join(','),
        external_methods.join(','),
        // [] without esm3_structure.
        generate_domain_embeddings.out.embeddings
            .filter { h5 -> h5.name == 'esm3_structure_domain_embeddings.h5' }
            .collect().ifEmpty([]),
        generate_domain_embeddings.out.afdb_report.collect().ifEmpty([]),
    )

    // A `url_*` given as a local path cannot be HEADed: stage it so its content is
    // hashed (each distinct file once). A missing path stays a recorded HEAD error.
    // toUnique, not unique: unique() mutates in place and a map's values view refuses that.
    def local_urls = manifestUrls(uniprot_dats).findAll { k, u -> !u.contains('://') && file(u).exists() }
        .collectEntries { k, u -> [(k): file(u)] }
    def local_paths = local_urls.values().toUnique()
    WRITE_RUN_MANIFEST(
        channel.of(manifestBase(uniprot_dats)).collectFile(name: 'manifest_base.json'),
        // release_db: a frozen run whose master fails CHECK_FROZEN_DB publishes no manifest.
        release_db,
        // [] when --external_test_sources left that source out.
        (ppidmComputed() || externalSourceWanted('single_domain_ppi')) && params.url_hippie ? file(params.url_hippie) : [],
        params.ppidm_tsv ? file(params.ppidm_tsv, checkIfExists: true) : [],
        !frozen && params.negative_ppi_parquet ? file(params.negative_ppi_parquet, checkIfExists: true) : [],
        // COMPUTE_PPIDM's report and per-source counts, hashed and summarised;
        // [] when PPIDM is not computed.
        COLLECT_DDI_DATA.out.ppidm_report.mix(COLLECT_DDI_DATA.out.ppidm_sources).collect().ifEmpty([]),
        COLLECT_DDI_DATA.out.candidate_pfam_mapping,
        local_urls.collect { k, f -> [k, local_paths.indexOf(f)] },
        local_paths,
        af_manifest_files.mix(structure_summaries, interpro_summary)
            .mix(frozen ? channel.value(frozen.dir.resolve('bundle_manifest.json')) : channel.empty())
            .collect(sort: { a, b -> a.name <=> b.name }).ifEmpty([]),
    )

    //
    // Collate and save software versions
    //
    // ppi-splitting captures no tool versions at all (no versions.yml, no
    // `topic:`), so there is nothing to mix in from it -- see the deviations
    // section of its integration plan.
    //
    ch_versions = ch_versions.mix(
        INIT_DOMAINSPLIT_DB.out.versions,
        COLLECT_DDI_DATA.out.versions,
        EXPORT_UNION_FAMILIES.out.versions,
        EXPORT_SPLIT_DDIS.out.versions,
        INGEST_SPLITS.out.versions,
        INSERT_EXTERNAL_SOURCES.out.versions,
        PRUNE_UNREPRESENTED_DDIS.out.versions,
        REPORT_DDI_ATTRITION.out.versions,
        generate_domain_embeddings.out.versions,
        ENRICH_DDI_DATABASE.out.versions,
        BUILD_EXTERNAL_TEST.out.versions,
        SUBSET_SPLIT_DB.out.versions,
        WRITE_RUN_MANIFEST.out.versions,
        REPORT_SPLIT_QC.out.versions,
    )

    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_' + 'pipeline_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true,
        )

emit:
    // The master: enriched *and* carrying every split's membership rows,
    // including the external test set BUILD_EXTERNAL_TEST wrote upstream.
    domainsplit_db    = scored_db
    split_db          = split_dbs.split_db
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

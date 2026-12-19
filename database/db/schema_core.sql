-- LoopWise core schema (PostgreSQL 16).
-- All coordinates GRCh38, 0-based half-open; anchors are single bins of the pipeline run.
-- Only significant-pixel contributors are calls; DTC membership is separate provenance.
-- Absence of a (loop, sample) row = no catalog annotation (not biological absence).

-- Fresh staging databases only. Existing core schema must never be destroyed here.
CREATE SCHEMA core;
SET search_path TO core;

CREATE TABLE release (
  release_id   text PRIMARY KEY,
  created_at   timestamptz NOT NULL DEFAULT now(),
  info         jsonb NOT NULL
);

CREATE TABLE background (
  background_id  text PRIMARY KEY,         -- biosample_group_id of metadata/samples.tsv
  display_label  text NOT NULL,            -- biosample group
  category       text NOT NULL,            -- cell line / primary cell / stem cell / tissue
  parental       text,                     -- names of the samples in the group
  tissue_of_origin text,
  n_maps         smallint NOT NULL
);

CREATE TABLE sample (
  sample_idx     smallint PRIMARY KEY,     -- order of the maps in the pipeline run, from 0
  sample_id      text UNIQUE NOT NULL,
  source         text NOT NULL,            -- 4DN / HIC (3DIV)
  background_id  text NOT NULL REFERENCES background,
  cell_raw       text, condition text, treatment text, perturbation text, timepoint text,
  differentiation text, genetic_modification text, study text, accessions text,
  protocol text, enzyme text,
  coverage       bigint NOT NULL,          -- 5-kb cooler total contact sum
  balance_qc     text, balance_evidence text, provenance text,
  valid_fraction real, available_fraction real,
  significant_pixels integer, tested_pixels bigint, calling_rate double precision,
  n_independent  integer, n_rescued integer, n_supporting integer NOT NULL CHECK (n_supporting=n_independent+n_rescued),
  uri            text NOT NULL,            -- source map, unmodified: <file>.mcool::/resolutions/<bin size>
  original_sample_name text NOT NULL, sample_name text NOT NULL, sample_state text NOT NULL, origin text NOT NULL,
  condition_class text NOT NULL, condition_detail text NOT NULL,
  condition_label text NOT NULL,           -- same as condition_detail; read by the website
  source_conflict boolean NOT NULL, metadata_note text, source_accessions text, evidence text
);

CREATE TABLE loop (
  loop_idx       integer PRIMARY KEY,      -- row order of the primary BEDPE
  group_loop_id  text UNIQUE NOT NULL,
  chrom          text NOT NULL,
  start1 integer NOT NULL, end1 integer NOT NULL,
  start2 integer NOT NULL, end2 integer NOT NULL,
  distance_bp    integer NOT NULL,
  patch_id       text NOT NULL,
  cluster_id     text NOT NULL,
  n_group_members      smallint NOT NULL,        -- local-group members (n_cluster_samples)
  n_supporting          smallint NOT NULL,        -- actual significant-pixel contributors
  n_supporting_biosample_groups integer NOT NULL,
  n_enriched_coordinates integer NOT NULL,
  n_sample_pixel_evidence integer NOT NULL,
  representative_balanced_sum double precision,
  best_input_qvalue double precision,
  orphan_qsum double precision,
  unionloops_filter_decision text,
  functional_class text,
  n_promoters_1 smallint, n_promoters_2 smallint, n_ccres_1 smallint, n_ccres_2 smallint,
  anchor1_id text NOT NULL, anchor2_id text NOT NULL
);

CREATE TABLE loop_support (
  loop_idx     integer  NOT NULL REFERENCES loop(loop_idx),
  sample_idx   smallint NOT NULL REFERENCES sample(sample_idx),
  strict_class text NOT NULL CHECK (strict_class IN ('Independent','Rescued')),
  strength     real,                        -- NULL when not measured (finite_mask false); never 0 as stand-in
  PRIMARY KEY (loop_idx, sample_idx)
);

-- Unique loops: identical anchor pairs counted once across local groups.
CREATE TABLE coordinate_support (
  chrom text NOT NULL, start1 integer NOT NULL, end1 integer NOT NULL, start2 integer NOT NULL, end2 integer NOT NULL,
  n_local integer NOT NULL,                -- loop records with these coordinates
  n_maps integer NOT NULL, n_groups integer NOT NULL,   -- supporting maps and biosample groups
  PRIMARY KEY (chrom, start1, start2)
);

CREATE TABLE pixel_evidence (
  loop_idx     integer NOT NULL,
  sample_idx   smallint NOT NULL,
  start1 integer NOT NULL, start2 integer NOT NULL,   -- pixel starts; a pixel is one bin pair
  balanced_observed double precision,
  q_lowleft double precision, q_donut double precision,
  q_vertical double precision, q_horizontal double precision
);

CREATE TABLE gene (
  gene_id text PRIMARY KEY, symbol text NOT NULL, chrom text NOT NULL,
  start integer NOT NULL, "end" integer NOT NULL, strand char(1) NOT NULL, biotype text,
  tss integer NOT NULL, promoter_start integer NOT NULL, promoter_end integer NOT NULL,
  gene_body_group_loops integer, promoter_group_loops integer, promoter_coordinate_pairs integer,
  connected_ccres integer, connected_els_ccres integer, supporting_samples integer,
  supporting_associations integer, supporting_backgrounds integer, partner_promoter_genes integer
);

CREATE TABLE anchor (
  anchor_id text PRIMARY KEY, chrom text NOT NULL, start integer NOT NULL, "end" integer NOT NULL,
  n_gene_bodies smallint, n_promoters smallint, n_ccres smallint
);

CREATE TABLE ccre (
  ccre_id text PRIMARY KEY, chrom text NOT NULL, start integer NOT NULL, "end" integer NOT NULL,
  native_class text NOT NULL
);

CREATE TABLE anchor_ccre (
  anchor_id text NOT NULL, ccre_id text NOT NULL, overlap_bp integer NOT NULL
);

CREATE TABLE loop_gene_link (
  loop_idx integer NOT NULL, gene_id text NOT NULL,
  relation text NOT NULL,                  -- promoter / gene_body
  gene_anchor_side smallint NOT NULL, overlap_bp integer NOT NULL
);

CREATE TABLE promoter_ccre_link (
  loop_idx integer NOT NULL, gene_id text NOT NULL, promoter_anchor_side smallint NOT NULL,
  ccre_id text NOT NULL, native_class text NOT NULL,
  promoter_overlap_bp integer, ccre_overlap_bp integer
);

CREATE TABLE gene_ccre (
  gene_id text NOT NULL, ccre_id text NOT NULL, native_class text NOT NULL,
  group_loop_records integer, coordinate_pairs integer, supporting_samples integer
);

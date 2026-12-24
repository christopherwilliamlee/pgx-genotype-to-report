-- Genotypes and names are in separate schemas, so analysts can be given one without the other.
CREATE SCHEMA IF NOT EXISTS pgx;
CREATE SCHEMA IF NOT EXISTS pgx_restricted;

CREATE TABLE IF NOT EXISTS pgx.participants (
    code  text PRIMARY KEY,
    assay text NOT NULL CHECK (assay IN ('exome', 'genome'))
);

CREATE TABLE IF NOT EXISTS pgx.genotypes (
    code    text NOT NULL REFERENCES pgx.participants (code),
    rsid    text NOT NULL,
    allele1 text NOT NULL,
    allele2 text NOT NULL,
    PRIMARY KEY (code, rsid)
);

CREATE TABLE IF NOT EXISTS pgx_restricted.names (
    code text PRIMARY KEY REFERENCES pgx.participants (code),
    name text NOT NULL
);

-- ClinPGx clinical annotations, the same two tables the Excel workbook mirrors.
CREATE SCHEMA IF NOT EXISTS clinpgx;

CREATE TABLE IF NOT EXISTS clinpgx.annotations (
    annotation_id bigint PRIMARY KEY,
    gene          text NOT NULL,
    rsid          text NOT NULL,
    level         text NOT NULL,
    drugs         text NOT NULL,
    category      text NOT NULL,
    population    text NOT NULL DEFAULT '',
    url           text NOT NULL,
    updated       date
);

CREATE TABLE IF NOT EXISTS clinpgx.genotype_texts (
    annotation_id bigint NOT NULL REFERENCES clinpgx.annotations (annotation_id) ON DELETE CASCADE,
    genotype      text NOT NULL,
    text          text NOT NULL,
    PRIMARY KEY (annotation_id, genotype)
);

CREATE INDEX IF NOT EXISTS annotations_rsid ON clinpgx.annotations (rsid);

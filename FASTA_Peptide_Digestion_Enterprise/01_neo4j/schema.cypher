CREATE CONSTRAINT peptide_sequence IF NOT EXISTS FOR (p:Peptide) REQUIRE p.sequence IS UNIQUE;
CREATE RANGE INDEX peptide_length IF NOT EXISTS FOR (p:Peptide) ON (p.length);

"""Stopword lists and context-sensitivity rules to eliminate regex false positives."""

from __future__ import annotations

# Clinical trial acronyms, units, Roman numerals, and common words that should NEVER be
# extracted as standalone gene symbols from free text.
HARD_STOPWORDS: frozenset[str] = frozenset(
    {
        # Common English / short words
        "A", "AN", "AND", "ARE", "AS", "AT", "BE", "BY", "CAN", "DAY", "DID", "DO",
        "END", "FOR", "FROM", "HAD", "HAS", "HAVE", "HER", "HIS", "HOW", "IF", "IN",
        "IS", "IT", "ITS", "LOW", "MAY", "MEN", "MIN", "MAX", "NEW", "NO", "NON",
        "NOR", "NOT", "NOW", "OF", "OFF", "OLD", "ON", "ONE", "OR", "OUR", "OUT",
        "OWN", "PER", "PRE", "PRO", "RAW", "RED", "RUN", "SEE", "SET", "SEX", "SHE",
        "SUB", "SUM", "SUN", "THE", "TOO", "TOP", "TRY", "TWO", "USE", "VIA", "WAS",
        "WAY", "WHO", "WHY", "YES", "YET", "YOU",
        # Clinical & trial jargon / abbreviations that collide with HGNC symbols
        "ALL", "AML", "CLL", "CML", "MDS", "MPN", "NHL", "HL", "DLBCL", "NSCLC", "SCLC",
        "CRC", "HCC", "RCC", "TNBC", "GBM", "GIST", "NET", "MM", "CUP",
        "AE", "AES", "SAE", "SAES", "TEAE", "TRAE", "DLT", "MTD", "RP2D",
        "CR", "PR", "SD", "PD", "ORR", "DCR", "DOR", "OS", "PFS", "DFS", "EFS", "RFS",
        "BID", "TID", "QID", "QD", "QW", "Q2W", "Q3W", "Q4W", "PRN",
        "IV", "PO", "SC", "IM", "IT", "IP", "ID", "SQ",
        "GI", "GU", "CNS", "CSF", "PNS", "CV", "CVS", "GI", "ENT",
        "CT", "MR", "MRI", "PET", "SPECT", "ECG", "EKG", "ECHO", "MUGA", "LVEF",
        "CBC", "WBC", "RBC", "ANC", "PLT", "HGB", "HCT", "MCV",
        "AST", "ALT", "ALP", "GGT", "LDH", "TBIL", "DBIL", "INR", "PT", "PTT", "APTT",
        "BUN", "CRCL", "EGFR",  # NOTE: eGFR handled case-sensitively! Uppercase EGFR is a gene.
        "GFR", "BMI", "BSA", "BP", "SBP", "DBP", "HR", "RR", "SPO2",
        "ECOG", "KPS", "NYHA", "WHO", "NCI", "NIH", "FDA", "EMA", "IRB", "IEC", "GCP",
        "ICH", "HIPAA", "GDPR", "PHI", "PII", "USA", "UK", "EU", "UN",
        "HIV", "HBV", "HCV", "HAV", "CMV", "EBV", "HPV", "HSV", "VZV", "TB", "COVID", "SARS",
        "DNA", "RNA", "MRNA", "CDNA", "CTDNA", "CFDNA", "PCR", "RTPCR", "QPCR", "NGS",
        "WES", "WGS", "FISH", "CISH", "SISH", "IHC", "ELISA", "FACS",
        "II", "III", "VI", "VII", "VIII", "IX", "XI", "XII",
        "STAGE", "GRADE", "PHASE", "ARM", "COHORT", "GROUP", "PART", "DOSE", "CYCLE",
        "STUDY", "TRIAL", "SITE", "TEST", "LAB", "SCAN", "BIOPSY", "TISSUE", "BLOOD",
        "CELL", "CELLS", "TUMOR", "CANCER", "MASS", "NODE", "BONE", "LUNG", "LIVER",
        "BRAIN", "SKIN", "HEART", "RENAL", "ORAL", "DRUG", "AGENT", "CARE", "FAST",
        "SAFE", "HOPE", "STAR", "BEST", "FULL", "GOOD", "HIGH", "LAST", "LEFT", "LIFE",
        "LINE", "LIST", "LONG", "MAIN", "MALE", "MEAN", "MICE", "MILD", "MODE", "MORE",
        "MOST", "MUST", "NAME", "NEAR", "NEED", "NEXT", "NONE", "NORM", "NOTE", "ONLY",
        "OPEN", "OVER", "PAIN", "PAIR", "PASS", "PAST", "PATH", "PEAK", "PLAN", "PLUS",
        "POST", "PURE", "RATE", "REAL", "REST", "RICH", "RISK", "ROLE", "RULE", "SAME",
        "SELF", "SEMI", "SHOW", "SIDE", "SIGN", "SIZE", "SLOW", "SOFT", "SOLE", "SOME",
        "SOON", "SORT", "STEP", "STOP", "SURE", "TAIL", "TAKE", "TALK", "TASK", "TEAM",
        "TERM", "THAT", "THEM", "THEN", "THIS", "THUS", "TIME", "TRUE", "TUBE", "TURN",
        "TYPE", "UNIT", "UPON", "USED", "USER", "VARY", "VERY", "VIEW", "WAIT", "WALK",
        "WALL", "WANT", "WARD", "WARM", "WARN", "WASH", "WEAK", "WEAR", "WEEK", "WELL",
        "WERE", "WEST", "WHAT", "WHEN", "WHOM", "WIDE", "WIFE", "WILD", "WILL", "WIND",
        "WING", "WIRE", "WISE", "WISH", "WITH", "WORD", "WORK", "WORM", "WORN", "WRAP",
        "YEAR", "ZERO", "ZONE",
        # Trial names / common acronym false positives that collide with HGNC
        "IMPACT", "TARGET", "MATCH", "TAPUR", "CHECK", "KEY", "KEYNOTE", "CHECKMATE",
        "COMPASS", "FOCUS", "QUEST", "PRIME", "PRISM", "SPARK", "VISTA", "ATLAS",
        "BRAVE", "CLEAR", "CREST", "CROWN", "FLAME", "GLOW", "GRACE", "LIGHT", "OASIS",
        "ORION", "PEARL", "PILOT", "PULSE", "REACH", "SCALE", "SCOPE", "SHINE", "SOLAR",
        "SWIFT", "TORCH", "TRACE", "TRUST", "UNITY", "VALOR", "VITAL",
        # Additional non-genomic medical terms
        "CD4", "CD8", "PSA", "CEA", "AFP", "CA125", "CA19", "HBA1C", "TSH", "T3", "T4",
        "LDL", "HDL", "TG", "CRP", "ESR", "RF", "ANA", "ANCA", "IGG", "IGM", "IGA", "IGE",
        "IL2", "IL6", "IFN", "TNF", "VEGF", "PD1", "PDL1", "CTLA4",
        "FSH", "LH", "ACTH", "GH", "ADH", "PTH", "BNP", "NTPROBNP",
        "G1", "G2", "G3", "G4", "T1", "T2", "T3", "T4", "N0", "N1", "N2", "N3", "M0", "M1",
        "RECIST", "RANO", "IMWG", "IWCLL", "LUGANO", "CTCAE", "CONSORT",
        "CAT", "DOG", "RAT", "PIG", "COW", "MAN", "SON", "ACE", "MAP", "CAP", "GAP",
        "KIT",  # handled explicitly via CONTEXT_SENSITIVE_GENES below!
    }
)

# Remove real major clinical genes from HARD_STOPWORDS and place them in CONTEXT_SENSITIVE_GENES
# so they match ONLY when adjacent to explicit genomic alteration terms (and in uppercase).
CONTEXT_SENSITIVE_GENES: frozenset[str] = frozenset(
    {
        "MET", "KIT", "RET", "ATM", "APC", "AR", "ER", "PR", "EGFR",
        "MAX", "BAD", "JUN", "FOS", "MYC", "SRC", "RAF", "RAS", "YES1",
        "APP", "FAS", "REST", "SON", "STAR", "F2", "F5", "F7", "F8", "F9",
        "C2", "C3", "C5", "C7", "ACE", "CAT", "LPL", "MPO", "VWF", "GAS",
        "PDL1", "CD274",
    }
)

EFFECTIVE_HARD_STOPWORDS: frozenset[str] = HARD_STOPWORDS - CONTEXT_SENSITIVE_GENES

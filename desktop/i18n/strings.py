"""User-facing strings for the Thundera web interface, in four languages.

Kept as one flat dict per language so a translator can work through a single
file without reading any code. Keys are stable identifiers; a missing key falls
back to English rather than showing a blank, so a partial translation still
yields a usable interface.

Translation notes for whoever revises these:
  * "resistance-associated" is a WHO grading term of art, not a description —
    keep the established wording in each language rather than translating it
    literally.
  * "Not assessed" must NOT read as "negative" or "susceptible". It means the
    input could not answer the question, which is clinically different from
    answering "no".
  * Terms kept in English on purpose because the field uses them that way:
    gene names, drug names in the determinant table, "assembly", "reads".
  * "Uncatalogued" is a grade the ENGINE assigns at run time to a change no
    catalogue rule covers — it is not a verdict. It must not be translated as
    anything implying "not resistant"; the variant simply has no rule yet, and
    it is shown precisely so a human can look at it.
"""

LANGUAGES = {
    "en": "English",
    "pt-br": "Português (Brasil)",
    "es": "Español",
    "fr": "Français",
}

DEFAULT = "en"

STRINGS = {
    "en": {
        "app_name": "Thundera",
        "tagline": "Resistance and lineage typing from a genome or raw reads",
        "step_input": "1. Your sequence",
        "step_catalogue": "2. Catalogue",
        "step_run": "3. Report",
        "input_hint": "Choose an assembly (FASTA) or sequencing reads (FASTQ). "
                      "Reads are preferred: assembly can introduce errors.",
        "input_mode": "What is this sequence?",
        "mode_assembly": "Assembled genome",
        "mode_amplicon": "Targeted panel (amplicon)",
        "mode_clinical": "Reads from a clinical sample",
        "mode_help": "This changes how a missing gene is interpreted. On an "
                     "assembled genome, a gene that is absent really is deleted. "
                     "On a panel or a clinical sample it may simply never have "
                     "been sequenced, so Thundera reports it as not assessed "
                     "instead of calling it deleted.",
        "catalogue_label": "Organism / catalogue",
        "run": "Generate report",
        "running": "Analysing…",
        "results": "Report",
        "predicted_resistance": "Predicted resistance",
        "determinants": "Determinants found",
        "no_resistance": "No resistance determinant found",
        "not_assessed": "Not assessed",
        "not_assessed_help": "These could not be evaluated from this type of "
                             "input. They are not negative results.",
        "lineage": "Lineage / genotype",
        "uncatalogued": "Uncatalogued variants, for review",
        "uncatalogued_help": "Changes in a catalogued gene that no rule covers. "
                             "Shown because a fixed-panel tool would hide them.",
        "grade_assoc_r": "Associated with resistance",
        "grade_assoc_r_interim": "Associated with resistance (interim)",
        "grade_uncertain": "Uncertain significance",
        "grade_not_assoc_r": "Not associated with resistance",
        "grade_not_assoc_r_interim": "Not associated with resistance (interim)",
        "grade_uncatalogued": "Uncatalogued",
        "gene": "Gene",
        "change": "Change",
        "drugs": "Drugs",
        "grade": "Grade",
        "ruo": "Research use only. Not for diagnostic procedures.",
        "ruo_detail": "Results have not been validated for clinical decision "
                      "making. A qualified laboratory professional must review "
                      "them before they inform patient care.",
        "version_stamp": "Catalogue {cat} · engine {engine}",
        "error": "Something went wrong",
        "privacy": "Your file is processed on this computer and is not uploaded.",
        "language": "Language",
    },
    "pt-br": {
        "app_name": "Thundera",
        "tagline": "Tipagem de resistência e linhagem a partir de um genoma ou de reads",
        "step_input": "1. Sua sequência",
        "step_catalogue": "2. Catálogo",
        "step_run": "3. Laudo",
        "input_hint": "Escolha uma montagem (FASTA) ou reads de sequenciamento "
                      "(FASTQ). Reads são preferíveis: a montagem pode introduzir erros.",
        "input_mode": "Que tipo de sequência é esta?",
        "mode_assembly": "Genoma montado",
        "mode_amplicon": "Painel direcionado (amplicon)",
        "mode_clinical": "Reads de amostra clínica",
        "mode_help": "Isto muda como a ausência de um gene é interpretada. Num "
                     "genoma montado, um gene ausente está realmente deletado. "
                     "Num painel ou amostra clínica ele pode simplesmente nunca "
                     "ter sido sequenciado, e então o Thundera reporta como não "
                     "avaliado em vez de chamar deleção.",
        "catalogue_label": "Organismo / catálogo",
        "run": "Gerar laudo",
        "running": "Analisando…",
        "results": "Laudo",
        "predicted_resistance": "Resistência predita",
        "determinants": "Determinantes encontrados",
        "no_resistance": "Nenhum determinante de resistência encontrado",
        "not_assessed": "Não avaliado",
        "not_assessed_help": "Não foi possível avaliar a partir deste tipo de "
                             "entrada. Não são resultados negativos.",
        "lineage": "Linhagem / genótipo",
        "uncatalogued": "Variantes não catalogadas, para revisão",
        "uncatalogued_help": "Alterações em gene catalogado que nenhuma regra "
                             "cobre. Mostradas porque uma ferramenta de painel "
                             "fixo as esconderia.",
        "grade_assoc_r": "Associada a resistência",
        "grade_assoc_r_interim": "Associada a resistência (interino)",
        "grade_uncertain": "Significado incerto",
        "grade_not_assoc_r": "Não associada a resistência",
        "grade_not_assoc_r_interim": "Não associada a resistência (interino)",
        "grade_uncatalogued": "Não catalogada",
        "gene": "Gene",
        "change": "Alteração",
        "drugs": "Fármacos",
        "grade": "Classificação",
        "ruo": "Apenas para uso em pesquisa. Não destinado a procedimentos diagnósticos.",
        "ruo_detail": "Os resultados não foram validados para decisão clínica. "
                      "Um profissional de laboratório qualificado deve revisá-los "
                      "antes de orientarem o cuidado do paciente.",
        "version_stamp": "Catálogo {cat} · motor {engine}",
        "error": "Algo deu errado",
        "privacy": "Seu arquivo é processado neste computador e não é enviado para fora.",
        "language": "Idioma",
    },
    "es": {
        "app_name": "Thundera",
        "tagline": "Tipificación de resistencia y linaje a partir de un genoma o de lecturas",
        "step_input": "1. Su secuencia",
        "step_catalogue": "2. Catálogo",
        "step_run": "3. Informe",
        "input_hint": "Elija un ensamblado (FASTA) o lecturas de secuenciación "
                      "(FASTQ). Se prefieren las lecturas: el ensamblado puede "
                      "introducir errores.",
        "input_mode": "¿Qué tipo de secuencia es esta?",
        "mode_assembly": "Genoma ensamblado",
        "mode_amplicon": "Panel dirigido (amplicón)",
        "mode_clinical": "Lecturas de muestra clínica",
        "mode_help": "Esto cambia cómo se interpreta la ausencia de un gen. En un "
                     "genoma ensamblado, un gen ausente está realmente delecionado. "
                     "En un panel o una muestra clínica puede que simplemente nunca "
                     "se haya secuenciado, por lo que Thundera lo informa como no "
                     "evaluado en lugar de declarar una deleción.",
        "catalogue_label": "Organismo / catálogo",
        "run": "Generar informe",
        "running": "Analizando…",
        "results": "Informe",
        "predicted_resistance": "Resistencia predicha",
        "determinants": "Determinantes encontrados",
        "no_resistance": "No se encontró ningún determinante de resistencia",
        "not_assessed": "No evaluado",
        "not_assessed_help": "No se pudieron evaluar con este tipo de entrada. "
                             "No son resultados negativos.",
        "lineage": "Linaje / genotipo",
        "uncatalogued": "Variantes no catalogadas, para revisión",
        "uncatalogued_help": "Cambios en un gen catalogado que ninguna regla cubre. "
                             "Se muestran porque una herramienta de panel fijo "
                             "los ocultaría.",
        "grade_assoc_r": "Asociada a resistencia",
        "grade_assoc_r_interim": "Asociada a resistencia (provisional)",
        "grade_uncertain": "Significado incierto",
        "grade_not_assoc_r": "No asociada a resistencia",
        "grade_not_assoc_r_interim": "No asociada a resistencia (provisional)",
        "grade_uncatalogued": "No catalogada",
        "gene": "Gen",
        "change": "Cambio",
        "drugs": "Fármacos",
        "grade": "Clasificación",
        "ruo": "Solo para uso en investigación. No destinado a procedimientos diagnósticos.",
        "ruo_detail": "Los resultados no se han validado para la toma de decisiones "
                      "clínicas. Un profesional de laboratorio cualificado debe "
                      "revisarlos antes de que orienten la atención del paciente.",
        "version_stamp": "Catálogo {cat} · motor {engine}",
        "error": "Algo salió mal",
        "privacy": "Su archivo se procesa en este ordenador y no se envía a ningún servidor.",
        "language": "Idioma",
    },
    "fr": {
        "app_name": "Thundera",
        "tagline": "Typage de la résistance et du lignage à partir d'un génome ou de lectures",
        "step_input": "1. Votre séquence",
        "step_catalogue": "2. Catalogue",
        "step_run": "3. Rapport",
        "input_hint": "Choisissez un assemblage (FASTA) ou des lectures de "
                      "séquençage (FASTQ). Les lectures sont préférables : "
                      "l'assemblage peut introduire des erreurs.",
        "input_mode": "De quel type de séquence s'agit-il ?",
        "mode_assembly": "Génome assemblé",
        "mode_amplicon": "Panel ciblé (amplicon)",
        "mode_clinical": "Lectures d'un échantillon clinique",
        "mode_help": "Ceci modifie l'interprétation de l'absence d'un gène. Dans un "
                     "génome assemblé, un gène absent est réellement délété. Dans "
                     "un panel ou un échantillon clinique, il peut simplement "
                     "n'avoir jamais été séquencé : Thundera le signale alors comme "
                     "non évalué plutôt que de conclure à une délétion.",
        "catalogue_label": "Organisme / catalogue",
        "run": "Générer le rapport",
        "running": "Analyse en cours…",
        "results": "Rapport",
        "predicted_resistance": "Résistance prédite",
        "determinants": "Déterminants trouvés",
        "no_resistance": "Aucun déterminant de résistance trouvé",
        "not_assessed": "Non évalué",
        "not_assessed_help": "Ces éléments n'ont pas pu être évalués avec ce type "
                             "d'entrée. Il ne s'agit pas de résultats négatifs.",
        "lineage": "Lignage / génotype",
        "uncatalogued": "Variants non catalogués, à examiner",
        "uncatalogued_help": "Changements dans un gène catalogué qu'aucune règle ne "
                             "couvre. Affichés parce qu'un outil à panel fixe les "
                             "masquerait.",
        "grade_assoc_r": "Associé à la résistance",
        "grade_assoc_r_interim": "Associé à la résistance (provisoire)",
        "grade_uncertain": "Signification incertaine",
        "grade_not_assoc_r": "Non associé à la résistance",
        "grade_not_assoc_r_interim": "Non associé à la résistance (provisoire)",
        "grade_uncatalogued": "Non catalogué",
        "gene": "Gène",
        "change": "Changement",
        "drugs": "Antibiotiques",
        "grade": "Classification",
        "ruo": "Réservé à la recherche. Ne pas utiliser pour des procédures diagnostiques.",
        "ruo_detail": "Les résultats n'ont pas été validés pour la décision clinique. "
                      "Un professionnel de laboratoire qualifié doit les examiner "
                      "avant qu'ils n'orientent la prise en charge du patient.",
        "version_stamp": "Catalogue {cat} · moteur {engine}",
        "error": "Une erreur est survenue",
        "privacy": "Votre fichier est traité sur cet ordinateur et n'est pas téléversé.",
        "language": "Langue",
    },
}


def t(lang, key, **fmt):
    """Look up `key` in `lang`, falling back to English for missing keys."""
    table = STRINGS.get(lang, STRINGS[DEFAULT])
    s = table.get(key) or STRINGS[DEFAULT].get(key) or key
    return s.format(**fmt) if fmt else s

# RhonEco_SEDLTS

## Diversité multifacette des communautés microbiennes sédimentaires des annexes fluviales du Rhône

Ce dépôt regroupe les scripts de traitement bioinformatique, d’analyse statistique et de visualisation développés dans le cadre d’un projet portant sur les communautés microbiennes sédimentaires des annexes fluviales du Rhône.

L’objectif général est d’étudier la structuration taxonomique, phylogénétique et fonctionnelle des communautés microbiennes le long d’un gradient de connectivité hydrologique, afin de mieux comprendre le rôle des annexes fluviales dans le fonctionnement écologique et biogéochimique des hydrosystèmes.

## Contexte scientifique

Les annexes fluviales du Rhône, localement appelées lônes, forment une mosaïque d’habitats latéraux plus ou moins connectés au chenal principal. Cette connectivité hydrologique influence fortement les conditions environnementales locales, notamment l’oxygénation, la matière organique, le pH, la température et la granulométrie des sédiments.

Ces gradients environnementaux peuvent structurer les communautés microbiennes sédimentaires, qui jouent un rôle central dans le fonctionnement des écosystèmes aquatiques et dans les cycles biogéochimiques, notamment le cycle du carbone.

## Objectifs du projet

Les analyses développées dans ce dépôt visent à explorer :

* la diversité taxonomique des communautés microbiennes ;
* la diversité phylogénétique des communautés ;
* la diversité fonctionnelle à partir de traits microbiens ;
* les relations entre communautés microbiennes, variables environnementales et connectivité hydrologique ;
* le potentiel fonctionnel associé à certains processus biogéochimiques, notamment liés au cycle du carbone.

## Organisation du dépôt

```text
RhonEco_SEDLTS/
├── Scripts/
│   ├── Traitement/
│   │   ├── 1_Preprocessing/
│   │   ├── 2_Processing/
│   │   ├── 3_taxoAssignment/
│   │   ├── 4_Clustering/
│   │   ├── 5_Curating/
│   │   ├── 6_Formating/
│   │   ├── 7_Cleanning/
│   │   ├── 8_Phylogeny/
│   │   ├── 9_Bactotrait/
│   │   └── 10_Picrust/
│   └── Analyse/
│       ├── H1_AlphaDiv/
│       └── H2_BetaDiv/
├── Results/
├── Documents/
└── README.md
```

## Description des dossiers

### `Scripts/Traitement/`

Ce dossier contient les scripts associés au traitement des données de séquençage et à la préparation des objets nécessaires aux analyses écologiques.

Les principales étapes sont organisées de manière chronologique :

* `1_Preprocessing/` : préparation initiale des fichiers et organisation des entrées ;
* `2_Processing/` : traitement bioinformatique des séquences ;
* `3_taxoAssignment/` : assignation taxonomique des séquences ;
* `4_Clustering/` : regroupement des séquences en unités taxonomiques ;
* `5_Curating/` : curation et contrôle qualité des données ;
* `6_Formating/` : formatage des tables pour les analyses sous R ;
* `7_Cleanning/` : nettoyage et filtrage des objets d’analyse ;
* `8_Phylogeny/` : construction ou intégration des informations phylogénétiques ;
* `9_Bactotrait/` : préparation des traits microbiens ;
* `10_Picrust/` : analyses du potentiel fonctionnel prédit.

### `Scripts/Analyse/`

Ce dossier contient les scripts d’analyses statistiques et graphiques.

* `H1_AlphaDiv/` : analyses de diversité alpha, richesse, diversité et métriques associées ;
* `H2_BetaDiv/` : analyses de diversité bêta, structuration des communautés, ordinations et tests multivariés.

### `Results/`

Ce dossier contient les résultats exportés légers issus des analyses, lorsque ceux-ci sont inclus dans le dépôt.

Les fichiers volumineux, données brutes et résultats intermédiaires lourds ne sont pas inclus dans ce dépôt.

### `Documents/`

Ce dossier regroupe les documents associés au projet, tels que des figures, supports ou rapports, lorsque leur taille permet leur dépôt sur GitHub.

## Analyses principales

Les scripts permettent notamment de réaliser :

* des analyses de composition des communautés microbiennes ;
* des analyses de diversité alpha ;
* des analyses de diversité bêta ;
* des ordinations multivariées, notamment PCA, PCoA, dbRDA et RLQ ;
* des analyses de variance multivariée de type PERMANOVA ;
* des analyses de dispersion bêta ;
* des analyses de diversité phylogénétique ;
* des analyses de traits fonctionnels microbiens ;
* des visualisations graphiques des gradients environnementaux et biologiques ;
* des analyses exploratoires du potentiel fonctionnel lié au cycle du carbone.

## Données

Les analyses reposent sur des données d’ADN sédimentaire issues d’échantillons collectés dans plusieurs annexes fluviales du Rhône.

Les communautés microbiennes sont étudiées à partir du marqueur 16S, ciblant principalement les bactéries et les archées.

Les données brutes de séquençage, fichiers intermédiaires volumineux et certains objets R lourds ne sont pas inclus dans ce dépôt afin de conserver une structure légère et facilement consultable.


## Reproductibilité

Les scripts sont organisés selon la progression générale du projet, depuis le traitement des données jusqu’aux analyses statistiques.
Certains chemins d’accès aux fichiers peuvent nécessiter une adaptation selon l’organisation locale des données.

Les données brutes et fichiers lourds n’étant pas inclus, le dépôt vise principalement à documenter la démarche d’analyse, la structure du pipeline et les scripts associés au projet.

## Auteur

Arthur Drouet
Master 2 BEE – Génomique Environnementale
Université Claude Bernard Lyon 1

## Projet

Travail réalisé dans le cadre d’un stage de Master 2 portant sur la diversité microbienne sédimentaire des annexes fluviales du Rhône.

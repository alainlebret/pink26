# Références : topologie discrète Bertrand / Couprie (opérateurs Pink)

PDF pour lecture locale uniquement (non redistribuables, exclus de Git par `.gitignore`). Références vérifiées via Crossref ; clés BibTeX dans `references.bib`. Les PDF libres se téléchargent depuis HAL : `https://hal.science/<id HAL>/document`.

## 1. Points simples et nombres topologiques (2D/3D)

- G. Bertrand, « Simple points, topological numbers and geodesic neighborhoods in cubic grids », Pattern Recognition Letters 15(10), pp. 1003-1011, 1994. [doi:10.1016/0167-8655(94)90032-9](https://doi.org/10.1016/0167-8655(94)90032-9) `bertrand1994simple` (pas de PDF libre)
- G. Bertrand, G. Malandain, « A new characterization of three-dimensional simple points », Pattern Recognition Letters 15(2), pp. 169-175, 1994. [doi:10.1016/0167-8655(94)90046-9](https://doi.org/10.1016/0167-8655(94)90046-9) `bertrand1994new` (pas de PDF libre)
- M. Couprie, G. Bertrand, « New Characterizations of Simple Points in 2D, 3D, and 4D Discrete Spaces », IEEE Transactions on Pattern Analysis and Machine Intelligence 31(4), pp. 637-648, 2009. [doi:10.1109/tpami.2008.117](https://doi.org/10.1109/tpami.2008.117) `couprie2009new` (PDF : 2009_Couprie_New_characterizations_simple_points.pdf, HAL hal-00622393)
- G. Bertrand, M. Couprie, N. Passat, « A note on 3-D simple points and simple-equivalence », Information Processing Letters 109(13), pp. 700-704, 2009. [doi:10.1016/j.ipl.2009.03.002](https://doi.org/10.1016/j.ipl.2009.03.002) `bertrand2009note` (PDF : 2009_Bertrand_Note_3D_simple_points_simple_equivalence.pdf, HAL hal-00622395)

Modules Pink : mctopo / mctopo3d (classification binaire des points : simple, nombres de connexité T, T-bar) ; lien aussi avec lnbtopo.

## 2. Noyaux critiques et amincissement parallèle

- G. Bertrand, « On critical kernels », Comptes Rendus. Mathématique 345(7), pp. 363-367, 2007. [doi:10.1016/j.crma.2007.09.001](https://doi.org/10.1016/j.crma.2007.09.001) `bertrand2007critical` (PDF : 2007_Bertrand_On_critical_kernels.pdf)
- G. Bertrand, M. Couprie, « Two-Dimensional Parallel Thinning Algorithms Based on Critical Kernels », Journal of Mathematical Imaging and Vision 31(1), pp. 35-56, 2008. [doi:10.1007/s10851-007-0063-0](https://doi.org/10.1007/s10851-007-0063-0) `bertrand2008twodimensional` (PDF : 2008_Bertrand_2D_parallel_thinning_critical_kernels.pdf, HAL hal-00622001)
- G. Bertrand, M. Couprie, « On Parallel Thinning Algorithms: Minimal Non-simple Sets, P-simple Points and Critical Kernels », Journal of Mathematical Imaging and Vision 35(1), pp. 23-35, 2009. [doi:10.1007/s10851-009-0152-3](https://doi.org/10.1007/s10851-009-0152-3) `bertrand2009parallel` (PDF : 2009_Bertrand_Parallel_thinning_minimal_non_simple_sets.pdf, HAL hal-00731784)
- G. Bertrand, M. Couprie, « A New 3D Parallel Thinning Scheme Based on Critical Kernels », DGCI 2006, LNCS 4245, Springer, pp. 580-591, 2006. [doi:10.1007/11907350_49](https://doi.org/10.1007/11907350_49) `bertrand2006new3d` (PDF : 2006_Bertrand_New_3D_parallel_thinning_critical_kernels.pdf, HAL hal-00622000)
- G. Bertrand, M. Couprie, « New 2D Parallel Thinning Algorithms Based on Critical Kernels », in Combinatorial Image Analysis (IWCIA 2006), LNCS 4040, Springer, pp. 45-59, 2006. `bertrand2006new2d` ([BC06b] ; pas de PDF local ; référence prise dans [3] de Couprie-Saude-Bertrand SIBGRAPI 2006 : titre, volume LNCS, pages, éditeur et année recoupés avec ce PDF, DOI et ville de l'éditeur non vérifiés)
- G. Bertrand, M. Couprie, « Powerful Parallel and Symmetric 3D Thinning Schemes Based on Critical Kernels », Journal of Mathematical Imaging and Vision 48(1), pp. 134-148, 2014. [doi:10.1007/s10851-012-0402-7](https://doi.org/10.1007/s10851-012-0402-7) `bertrand2014powerful` (PDF : 2014_Bertrand_Powerful_parallel_symmetric_3D_thinning.pdf, HAL hal-00828450)
- G. Bertrand, M. Couprie, « Isthmus based parallel and symmetric 3D thinning algorithms », Graphical Models 80, pp. 1-15, 2015. [doi:10.1016/j.gmod.2015.05.001](https://doi.org/10.1016/j.gmod.2015.05.001) `bertrand2015isthmus` (pas de PDF libre)
- M. Couprie, G. Bertrand, « Asymmetric parallel 3D thinning scheme and algorithms based on isthmuses », Pattern Recognition Letters 76, pp. 22-31, 2016. [doi:10.1016/j.patrec.2015.03.014](https://doi.org/10.1016/j.patrec.2015.03.014) `couprie2016asymmetric` (PDF : 2016_Couprie_Asymmetric_parallel_3D_thinning_isthmuses.pdf, HAL hal-01217974)

Amincissements parallèles classiques (2D, sans preuve de préservation de la topologie ; Pink : `lskelzhangwang`, `lskelguohall`) :

- Y. Y. Zhang, P. S. P. Wang, « A modified parallel thinning algorithm », Proc. 9th International Conference on Pattern Recognition (ICPR), pp. 1023-1025, 1988. `zhang1988modified` (non vérifié : pas de PDF local ; titre d'après le commentaire de `lskelpar.c`, pages et actes d'après la littérature citant l'article ; pas de DOI vérifié)
- Z. Guo, R. W. Hall, « Fast fully parallel thinning algorithms », CVGIP: Image Understanding 55(3), pp. 317-328, 1992. `guo1992fast` (non vérifié : pas de PDF local ; revue, volume et pages d'après la littérature, pas de DOI vérifié)

Modules Pink : lskelpar / lskelpar3d / mcskel2d / mcskel3d.

## 3. Squelettes homotopiques séquentiels et guidés par la distance

- M. Couprie, A. Saude, G. Bertrand, « Euclidean homotopic skeleton based on critical kernels », Proc. SIBGRAPI 2006, IEEE, pp. 307-314, 2006. [doi:10.1109/sibgrapi.2006.16](https://doi.org/10.1109/sibgrapi.2006.16) `couprie2006euclidean` (PDF : 2006_Couprie_Euclidean_homotopic_skeleton_critical_kernels.pdf)
- M. Couprie, D. Coeurjolly, R. Zrour, « Discrete bisector function and Euclidean skeleton in 2D and 3D », Image and Vision Computing 25(10), pp. 1543-1556, 2007. [doi:10.1016/j.imavis.2006.06.020](https://doi.org/10.1016/j.imavis.2006.06.020) `couprie2007discrete` (PDF : 2007_Couprie_Discrete_bisector_Euclidean_skeleton.pdf)
- M. Couprie, G. Bertrand, « Discrete Topological Transformations for Image Processing », in Digital Geometry Algorithms (Brimkov & Barneva, eds), LNCVB 2, Springer, pp. 73-107, 2012. [doi:10.1007/978-94-007-4174-4_3](https://doi.org/10.1007/978-94-007-4174-4_3) `couprie2012discrete` (PDF : 2012_Couprie_Discrete_topological_transformations.pdf, HAL hal-00727377)

- G. Bertrand, M. Couprie, « Transformations topologiques discrètes », in Géométrie discrète et images numériques (D. Coeurjolly, A. Montanvert, J.-M. Chassery, éds), Hermès, 2007, pp. 187-209 (cité [BC07] par Pink : skeleton, skelcurv). `bertrand2007transformations` (pas de DOI ; pages d'après la doc de Pink ; chapitre en ligne chez l'auteur, non vérifié)

Modules Pink : lskeletons / lsquelbin (et lsquelbin pour l'axe médian / bissectrice discrète).

## 4. Topologie en niveaux de gris, noyaux homotopiques, lambda-noyaux

- G. Bertrand, J.C. Everat, M. Couprie, « Image segmentation through operators based upon topology », Journal of Electronic Imaging 6(4), pp. 395-405, 1997. [doi:10.1117/12.276856](https://doi.org/10.1117/12.276856) `bertrand1997image` ([BEC97] ; pas de PDF local ; titre, revue, volume, numéro, pages et année recoupés avec la référence 4 de [CBB01], DOI de Crossref)
- M. Couprie, F.N. Bezerra, G. Bertrand, « Topological operators for grayscale image processing », Journal of Electronic Imaging 10(4), pp. 1003-1015, 2001. [doi:10.1117/1.1408316](https://doi.org/10.1117/1.1408316) `couprie2001topological` ([CBB01] ; PDF : 2001_Couprie_Topological_operators_grayscale.pdf, HAL hal-00622474)

Modules Pink : lhtkern / lhtkern3d / llambdakern.

## 5. Ligne de partage des eaux topologique

- M. Couprie, G. Bertrand, « Topological gray-scale watershed transformation », Vision Geometry VI, Proc. SPIE vol. 3168, pp. 136-146, 1997. [doi:10.1117/12.292778](https://doi.org/10.1117/12.292778) `couprie1997topological` ([CB97] ; pas de PDF local ; volume, pages et année recoupés avec la référence 9 de [CNB05], non vérifié sur l'article)
- G. Bertrand, « On Topological Watersheds », Journal of Mathematical Imaging and Vision 22(2-3), pp. 217-230, 2005. [doi:10.1007/s10851-005-4891-5](https://doi.org/10.1007/s10851-005-4891-5) `bertrand2005topological` ([Ber05] ; PDF : 2005_Bertrand_On_topological_watersheds.pdf, HAL hal-00622398 ; pages 217-230 vérifiées sur la page de garde HAL)
- M. Couprie, L. Najman, G. Bertrand, « Quasi-Linear Algorithms for the Topological Watershed », Journal of Mathematical Imaging and Vision 22(2-3), pp. 231-249, 2005. [doi:10.1007/s10851-005-4892-4](https://doi.org/10.1007/s10851-005-4892-4) `couprie2005quasi` ([CNB05] ; PDF : 2005_Couprie_Quasi_linear_topological_watershed.pdf, HAL hal-00622399 ; pages 231-249 vérifiées sur la page de garde HAL)

Modules Pink : lwshedtopo.

## 6. Classification des points (ltopotypes)

- G. Malandain, G. Bertrand, N. Ayache, « Topological segmentation of discrete surfaces », International Journal of Computer Vision 10(2), pp. 183-197, 1993. [doi:10.1007/BF01420736](https://doi.org/10.1007/BF01420736) `malandain1993topological` (PDF : 1993_Malandain_Topological_segmentation_discrete_surfaces.pdf, HAL inria-00615046)
- Pour le reste, aucune référence dédiée ; voir rubriques 1 et 4.

Modules Pink : ltopotypes / lnbtopo. Pink (doc de nbtopo.c) cite [BEC97] et [CBB01] pour les nombres de connexité T++, T+, T-, T-- en niveaux de gris (voir rubrique 4) ; la doc de ltopotypes n'existe pas dans la doc en ligne, aucune référence propre trouvée.

## Notes
- Sigles des commentaires de pink26 : [BC08] = `bertrand2008twodimensional`, [BC06] = `bertrand2006new3d`, [BC06b] = `bertrand2006new2d`, [BC14] = `bertrand2014powerful`, [CB16] = `couprie2016asymmetric`, [BEC97] = `bertrand1997image`, [CBB01] = `couprie2001topological`, [CB97] = `couprie1997topological`, [Ber05] = `bertrand2005topological`, [CNB05] = `couprie2005quasi`.
- JMIV 48(1) « Powerful... » : en ligne 2012, numéro imprimé janvier 2014 (année retenue : 2014).
- La doc Pink (wshedtopo.c) écrit « SPIE Vision Geometry V » pour le vol. 3168 ; l'éditeur indique « Vision Geometry VI ».
- [BC07] : les pages 187-209 viennent de la doc de Pink (`src/com/skelcurv.c`), non recoupées avec le volume imprimé ; pas de DOI ni d'ISBN vérifié, donc omis.
- Ajouts hors liste initiale : Bertrand-Couprie JMIV 35(1) 2009 (MNS, P-simple), Couprie-Saude-Bertrand SIBGRAPI 2006, Couprie-Bertrand PRL 2016 (isthmes asymétriques).

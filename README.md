### English Version
# SVD for Tensors

Project for the course Numerical Linear Algebra, MSc in Mathematics, University of Milano-Bicocca (academic year 2025/26).
Authors: Edoardo Venturoli, Linda Ferrari, Chiara Frontini.

A study of the singular value decomposition for third-order tensors, with two applications. All code is written in MATLAB. The full report is in `progetto_NLA.pdf`.

## Theory
- **t-product** and tubal algebra (via block circulant matrices and the FFT)
- **t-SVD** based on the Fourier transform
- **t-SVDM**, a generalisation to the ⋆M-product with any invertible transform M, together with the corresponding Eckart-Young optimality result
- **HOSVD** and truncated HOSVD (tr-HOSVD), based on the Tucker decomposition
- Comparison between tr-HOSVD and t-SVDM: the truncated t-SVDM approximation is never worse than the corresponding tr-HOSVD one

## Application 1: compression of video data
Video `traffic.mj2` (included in MATLAB): 120 grayscale frames of size 120×160, stored as a tensor A ∈ R^(160×120×120). We compare the truncated t-SVDM (with M the DFT matrix) with two tr-HOSVD variants chosen to match its compression ratio (CR).

| Method | Truncation | CR | Relative error |
|---|---|---|---|
| t-SVDM | γ = 0.998 | 3.67 | 0.0447 |
| t-SVDM | γ = 0.996 | 7.14 | 0.0632 |
| tr-HOSVD 1 (mode 2 only) | k2 = 25 | 4.41 | 0.1108 |
| tr-HOSVD 1 (mode 2 only) | k2 = 11 | 9.12 | 0.1537 |
| tr-HOSVD 2 (balanced) | (92, 69, 69) | 4.91 | 0.0640 |
| tr-HOSVD 2 (balanced) | (70, 53, 53) | 10.45 | 0.0864 |

At CR ≈ 7.1 the t-SVDM reaches a relative error of 0.063, about the same as tr-HOSVD 2 at the lower CR of 4.9, and well below tr-HOSVD 1 at CR 4.4.
The rank of the frontal slices in the Fourier domain drops quickly in the first slices (static background) and then stays roughly constant, around 20 for γ = 0.998 and around 10 for γ = 0.996 (moving cars).

## Application 2: image deblurring
Model B = A ∗ X + E, with the image stored as an m×1×n tensor and blur modelled as a t-product. We solve the Tikhonov-regularised least squares problem min ‖A∗X − B‖² + λ²‖X‖²: the t-SVD is used implicitly, since for these blur operators the singular values are the Fourier coefficients of the kernel.

Experiment on a photo of the Moon (taken by us): Gaussian kernel with σ = 6 and support length 30, λ = 10^-4. Relative error of the reconstruction: 0.2821. The choice of λ was made by trial and error.

## Repository structure
- `[script_video_compression.m]`: Application 1
- `[script_deblurring.m]`: Application 2
- `[functions/]`: t-product, t-SVD, t-SVDM, HOSVD
- `images/`: the Moon image and results
- `report.pdf`

## Requirements

MATLAB (the video is loaded with `VideoReader('traffic.mj2')`).

### Italian Version
# SVD per tensori

Progetto per il corso di Numerical Linear Algebra, Laurea Magistrale in Matematica, Università di Milano-Bicocca (a.a. 2025/26).
Autori: Edoardo Venturoli, Linda Ferrari, Chiara Frontini.

Studio della decomposizione ai valori singolari per tensori del terzo ordine, con due applicazioni. Tutto il codice è in MATLAB. La relazione completa (in inglese) è in `progetto_NLA.pdf`.

## Teoria
- **t-prodotto** e algebra tubale (tramite matrici circolanti a blocchi e FFT)
- **t-SVD** basata sulla trasformata di Fourier
- **t-SVDM**, generalizzazione al ⋆M-prodotto con una trasformata invertibile qualsiasi M, e relativo teorema di Eckart-Young
- **HOSVD** e HOSVD troncata (tr-HOSVD), basate sulla decomposizione di Tucker
- Confronto tra tr-HOSVD e t-SVDM: l'approssimazione con t-SVDM troncata non è mai peggiore di quella con tr-HOSVD

## Applicazione 1: compressione di un video
Video `traffic.mj2` (incluso in MATLAB): 120 frame in scala di grigi di dimensione 120×160, salvati in un tensore A ∈ R^(160×120×120). Confrontiamo la t-SVDM troncata (con M la matrice DFT) con due varianti di tr-HOSVD scelte per avere un rapporto di compressione (CR) simile.

| Metodo | Troncamento | CR | Errore relativo |
|---|---|---|---|
| t-SVDM | γ = 0,998 | 3,67 | 0,0447 |
| t-SVDM | γ = 0,996 | 7,14 | 0,0632 |
| tr-HOSVD 1 (solo modo 2) | k2 = 25 | 4,41 | 0,1108 |
| tr-HOSVD 1 (solo modo 2) | k2 = 11 | 9,12 | 0,1537 |
| tr-HOSVD 2 (bilanciata) | (92, 69, 69) | 4,91 | 0,0640 |
| tr-HOSVD 2 (bilanciata) | (70, 53, 53) | 10,45 | 0,0864 |

Con CR ≈ 7,1 la t-SVDM ha un errore relativo di 0,063, quasi uguale a quello della tr-HOSVD 2 con CR più basso (4,9) e molto inferiore a quello della tr-HOSVD 1 con CR 4,4.
Il rango delle sezioni frontali nel dominio di Fourier cala velocemente nelle prime sezioni (sfondo statico) e poi resta circa costante, intorno a 20 per γ = 0,998 e a 10 per γ = 0,996 (movimento delle auto).

## Applicazione 2: deblurring di un'immagine
Modello B = A ∗ X + E, con l'immagine salvata come tensore m×1×n e la sfocatura modellata come t-prodotto. Risolviamo il problema ai minimi quadrati con regolarizzazione di Tikhonov min ‖A∗X − B‖² + λ²‖X‖²: la t-SVD viene usata implicitamente, perché per questi operatori i valori singolari sono i coefficienti di Fourier del nucleo.

Esperimento su una foto della Luna (scattata da noi): nucleo gaussiano con σ = 6 e supporto di lunghezza 30, λ = 10^-4. Errore relativo della ricostruzione: 0,2821. Il parametro λ è stato scelto per tentativi.

## Struttura del repository
- `[script_compressione_video.m]`: applicazione 1
- `[script_deblurring.m]`: applicazione 2
- `[functions/]`: t-prodotto, t-SVD, t-SVDM, HOSVD
- `images/`: immagine della Luna e risultati
- `report.pdf`

## Requisiti
MATLAB (il video si carica con `VideoReader('traffic.mj2')`).

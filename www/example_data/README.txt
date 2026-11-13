VisiumFlow example data
=======================

Each example in "Select Input format" is one ZIP file in this folder:

  GSE230207.zip                            Example Visium data (GSE230207)
                                           four Visium tumour microenvironment samples
                                           (TME_IME, TME_IMS, TME_cold, TME_hot), 55 um spots
  VisiumHD_human_kidney_bins.zip           Example Visium HD bins (10x human kidney)
                                           8 um and 16 um bins of a 2 x 2 mm region
  VisiumHD_human_kidney_segmentation.zip   Example Visium HD cell segmentation (10x human kidney)
                                           Space Ranger cell segmentation of the same region

The two Visium HD examples are a 2 x 2 mm region (x 5.0-7.0 mm, y 6.6-8.6 mm of
the high-resolution image) of the 10x Genomics public dataset "Visium HD Spatial
Gene Expression Library, Human Kidney (FFPE)", Space Ranger 4.0.1, CC BY 4.0:
https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe-v4
The region's high-resolution H&E image is used as both tissue images.

When an example is selected and Submit is clicked, VisiumFlow
  1. uses the extracted folder here (for example GSE230207/) if it is complete;
  2. otherwise extracts the ZIP from this folder;
  3. otherwise downloads the ZIP once from
       https://www.gudalab-rtools.net/VisiumFlow/example_data/<ZIP name>
     saves it here and extracts it;
then starts the analysis. The extracted folders can be deleted at any time;
they are recreated from the ZIPs.

For the web server: keep the three ZIPs in www/example_data of the deployed
VisiumFlow app, so they are served at the URL above.
For GitHub: the ZIPs and extracted folders are too large for a repository and
are listed in .gitignore; the app downloads them on first use.

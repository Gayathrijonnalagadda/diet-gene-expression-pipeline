# Diet and Gene Expression Pipeline

A simple Python project to explore how a **low-carbohydrate ketogenic diet** changes gene activity in the mouse liver.

## Why I Made This Project

I am interested in how diet affects blood sugar control and diabetes. Low-carb or ketogenic diets are popular for stabilizing glucose, but I wanted to see the real molecular evidence — which genes in the liver turn on or off when carbs are very low.

This project uses public data from a published study (GSE115342) to answer that question.

## What the Project Does

The script automatically:
- Downloads processed gene expression results from NCBI GEO.
- Loads the data.
- Finds key metabolic genes.
- Shows their fold change (up or down) in the ketogenic diet vs normal chow.
- Creates two plots:
  - Horizontal bar plot of fold changes for selected genes.
  - Volcano plot of all significant genes (with key genes highlighted).

Run `python main.py` — everything runs by itself!

All results are saved in the `output/` folder.

## Scientific Question & What We Found

**Question**: How does a low-carbohydrate ketogenic diet change the expression of glucose and fat metabolism genes in the liver?

**Key Findings** (from the data):
- **Fat synthesis genes are strongly downregulated** (blue bars):
  - Fasn (fatty acid synthase)
  - Acaca (acetyl-CoA carboxylase)
  → The liver reduces new fat production when dietary fat is high.
- **Some expected ketogenic markers showed downregulation** (also blue):
  - G6pc (glucose-6-phosphatase)
  - Pdk4 (pyruvate dehydrogenase kinase 4)

**Note on colors and direction**:  
In the bar plot, **red = upregulated** (positive log2 fold change) and **blue = downregulated** (negative log2 fold change) in the ketogenic diet group compared to chow.  
Even though classic ketogenic biology often shows G6pc and Pdk4 upregulated, in this study they appear downregulated. This may be due to the specific mouse model used (obese ob/ob mice) or experimental conditions — biological responses can vary.

Overall, the data shows a clear shift: reduced fat synthesis and altered glucose handling in the liver under ketogenic conditions.

## Tools Used

- **Python** with:
  - `requests` – download files
  - `pandas` – handle tables
  - `matplotlib` – create plots
- Public data from **NCBI GEO** (study GSE115342)

Install dependencies:
```bash
pip install requests pandas matplotlib
```

## Reference

Original study:  
Okuda T, et al. (2019). Effects of a low carbohydrate ketogenic diet on gene expression in mouse tissues.  
PubMed IDs: 31110277, 31687435, 31815184

GEO accession: GSE115342  
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115342

## How to Run

1. Run:
   ```bash
   python main.py
   ```
2. Check the `output/` folder for plots and data.

Feel free to modify the gene list or try other GEO datasets!

Created by Gayathri Jonnalagadda – January 2026


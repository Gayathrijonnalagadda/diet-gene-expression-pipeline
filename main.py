from pipeline import download_geo_data, load_geo_expression, analyze_liver_results, \
    plot_fold_changes, plot_volcano

genes_of_interest = ['Gck', 'Pck1', 'Tcf7l2', 'Ppargc1a', 'Fasn', 'Pdk4', 'G6pc', 'Hmgcs2', 'Acaca']


def main():
    print("Starting Diet Gene Expression Pipeline\n")

    txt_path = download_geo_data()  # or your liver suppl function

    if txt_path:
        df = load_geo_expression(txt_path)

        results = analyze_liver_results(df)

        if not results.empty:
            plot_fold_changes(results)
            plot_volcano(df, genes_of_interest)


if __name__ == "__main__":
    main()
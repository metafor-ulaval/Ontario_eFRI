# Render the website (docs/) ----
# Whole website at once
quarto::quarto_render()

# Or one page at a time, in the order of the navbar (_quarto.yml)
quarto::quarto_render("./index.qmd")
quarto::quarto_render("./data_and_method.qmd")
quarto::quarto_render("./project_outputs.qmd")
quarto::quarto_render("./performance.qmd")
quarto::quarto_render("./recommendations.qmd")
quarto::quarto_render("./segmentation_parameters_optimisation.qmd")

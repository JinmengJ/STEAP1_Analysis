# Load this catalog, evaluate packages and notebook_setup, then evaluate one recipe with its documented inputs.

plotting_code <- list()

# Load compatible plotting packages, with ggh4x also required for UMAP axis guides.
plotting_code$packages <- quote({
    library(Seurat)
    library(ggplot2)
    library(dplyr)
    library(tidyr)
    library(magrittr)
    library(grid)
    library(ggrepel)
    library(scales)
    library(RColorBrewer)
    library(paletteer)
    library(ggpubr)
    library(ggsignif)
    library(viridis)
    library(tricycle)
    library(rstatix)
    library(enrichplot)
    library(aplot)
    library(stringr)
})

# Define original plotting utilities and colors without calculating analysis inputs.
plotting_code$notebook_setup <- quote({
    fancy_options <- function(repr.plot.width, repr.plot.height) {
        options(repr.plot.width = repr.plot.width, repr.plot.height = repr.plot.height)
    }
    fancy_strsplit <- function(geneStr) {
        strsplit(geneStr, "\\/")[[1]]
    }
    fancy_save_pic <- function(width = 5, height = 5, names = NULL, dir = "pic", plot = last_plot()) {
        if(! dir.exists(dir)) {
            dir.create(dir)
        }
        if(is.null(names) || nchar(names) == 0) {
            timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S_%OS3")
            rand_str <- paste(sample(c(letters, LETTERS, 0:9), 6, replace = TRUE), collapse = "")
            names <- paste0(dir, "/", "plot_", timestamp, "_", rand_str, ".pdf")
        }
        ggsave(filename = names, width = width, height = height, plot = plot)
    }
    col3 = as.character(paletteer_d("ggthemes::Tableau_20"))
    col4 = as.character(paletteer_d("ggsci::nrc_npg"))
    col6 <- c("#f1c142", "#c45634", "#4e8bbd", "#d03d89", "#7d4165", "#3c906f", "#f57c30",
        "#3bb6ad", "#4c5054",
        "#5a63a4", "#9271a8")
    col7 <- c(
        "#96C3D8", "#5D9BBE", "#F5B375", "#C0937E", "#67A59B", "#A4D38E",
        "#4A9D47", "#F19294", "#E45A5F", "#3477A9", "#BDA7CB", "#684797",
        "#9983B7", "#CD9A99", "#DD4B52", "#DA8F6F", "#F58135"
    )
})

# Define the original expression plotting helper with its cell-level Wilcoxon annotation.
plotting_code$external_withinstats <- quote({
    fancyWithinstats <- function(data,
        gene,
        group_name,
        vjust = - 2.5,
        draw_segment_line = TRUE,
        geom_text_size = 5,
        dot_size = 3,
        use_sig_marker = FALSE,
        rec_fill_color = c("white", "#98b6de"),
        rec_border_color = c("black", "#014aa966"),
        dot_fill_color = c("black", "#8ab2e6")) {
        data %<>%
        dplyr::select({ { gene}}, { { group_name}}) %>%
        drop_na()
        colnames(data) <- c("gene", "group")
        group <- names(table(data[2]))
        max_y <- c()
        min_y <- c()
        mean_y <- c()
        temp_cluster <- c()
        for(i in 1:length(group)) {
            temp_cluster <- data[data$group == names(table(data$group))[i],
            ]
            max_y <- c(max_y, max(temp_cluster$gene))
            min_y <- c(min_y, min(temp_cluster$gene))
            mean_y <- c(mean_y, mean(temp_cluster$gene))
        }
        rec_df <- data.frame(group = group, max_y = max_y, min_y = min_y, mean_y = mean_y)
        data$group_index <- match(data$group, names(table(data$group)))
        if(draw_segment_line) {
            segment_line_df <- data.frame(y = data[data$group == names(table(data$group))[1],
                    ]$gene,
                x = 1,
                y2 = data[data$group == names(table(data$group))[2], ]$gene,
                x2 = 2)
        } else {
            segment_line_df <- data.frame(x = 0, x2 = 0, y = 0, y2 = 0)
        }
        sig_df <- data.frame(x = c(1, 1, 2, 2),
            y = c(rec_df$max_y[1] + ceiling(max(rec_df$max_y) * 10 / 15) / 10,
                max(rec_df$max_y) + ceiling(max(rec_df$max_y) * 10 / 10) / 10,
                max(rec_df$max_y) + ceiling(max(rec_df$max_y) * 10 / 10) / 10,
                rec_df$max_y[2] + ceiling(max(rec_df$max_y) * 10 / 15) / 10
        ))
        set.seed(123)
        result <- wilcox_test(data = data, `gene` ~ `group`)
        p_value <- paste("p.value=", round(result$p, digits = 3))
        if(use_sig_marker) {
            p_value <- ifelse(result$p > 0.05, "ns",
                ifelse(result$p > 0.01, "*",
                    ifelse(result$p > 0.001, "**",
                        ifelse(result$p > 0.0001, "***", "****"))))
        }
        ggplot(data) +
        geom_col(data = rec_df, aes_(x = ~ group, y = ~ mean_y, width = 0.6), fill = rec_fill_color,
            color = rec_border_color) +
        geom_point(data = data, aes_(x = ~ group, y = ~ gene, color = ~ group), size = dot_size) +
        geom_line(data = sig_df, aes_(x = ~ x, y = ~ y)) +
        geom_segment(data = segment_line_df, aes_(x = ~ x, xend = ~ x2, y = ~ y, yend = ~ y2)) +
        geom_text(aes_(x = 1.5, y = max(rec_df$max_y),
                label = p_value), vjust = vjust, size = geom_text_size) +
        theme_classic(base_size = 14) +
        theme(
            plot.title = element_text(size = 20, hjust = 0.5),
            legend.position = "none",
            axis.text.x = element_text(size = 20),
            axis.text.y = element_text(size = 22),
            axis.ticks.length = unit(.3, "cm"),
            axis.line.x = element_line(size = .5),
            axis.line.y = element_line(size = .5)) +
        scale_y_continuous(expand = c(0, 0)) +
        expand_limits(y = c(0, max(rec_df$max_y) + ceiling(max(rec_df$max_y) / 5 * 10) / 10)) +
        scale_color_manual(values = dot_fill_color) +
        xlab("") +
        ylab("") +
        ggtitle(gene)
    }
})

# Define the original GSEA drawing helper for existing enrichment results.
plotting_code$external_gsea_go <- quote({
    fancyGSEA_GO <- function(gsea_result,
        id,
        geneSetID = NULL,
        fancyColor = TRUE,
        show_pvalue = FALSE,
        titlesize = 16,
        legendXMin = .1,
        legendXMax = .4,
        legendYMin = .4,
        legendYMax = .6) {
        gsInfo <- utils::getFromNamespace("gsInfo", "enrichplot")
        tableGrob2 <- utils::getFromNamespace("tableGrob2", "enrichplot")
        gsdata <- gsInfo(gsea_result, id)
        base_size <- 1
        pvalue_table = TRUE
        ES_geom = "line"
        base_size = 11
        rel_heights = c(1., .3, .3)
        subplots = 1:3
        title = stringr::str_to_title(unique(gsdata$Description))
        ES_geom <- match.arg(ES_geom, c("line", "dot"))
        geneList <- position <- NULL
        if(length(gsdata) == 0) {
            if(length(id) == 1) {
                gsdata <- gsInfo(x, id)
            } else {
                gsdata <- do.call(rbind, lapply(id, gsInfo, object = x))
            }
        }
        p <- ggplot(gsdata, aes_(x = ~ x)) + xlab(NULL) +
        theme_classic(base_size) +
        scale_x_continuous(expand = c(0, 0))
        es_layer <- geom_line(aes_(y = ~ runningScore, color = ~ runningScore),
            size = 1)
        p.res <- p + es_layer +
        theme(legend.position = c(.8, .8), legend.title = element_blank(),
            legend.background = element_rect(fill = "transparent")) +
        geom_hline(yintercept = 0, linetype = "52", color = "grey93")
        p.res <- p.res + ylab("Running Enrichment Score") +
        theme(axis.text.x = element_blank(),
            axis.text.y = element_text(size = 18),
            axis.title = element_text(size = titlesize),
            axis.ticks.x = element_blank(),
            axis.line.x = element_blank(),
            plot.margin = margin(t = .2, r = .2, b = 0.1, l = .2, unit = "cm"))
        labelData <- c()
        if(length(geneSetID) > 0) {
            labelData <- gsdata[gsdata$gene %in% geneSetID, ]
        } else {
            labelData <- gsdata
        }
        p.res <- p.res +
        ggplot2::geom_segment(data = gsdata[gsdata$gene %in% strsplit(gsea_result[id,
                        ]$core_enrichment, "\\/")[[1]], ],
            ggplot2::aes_(xend = ~ x, y = ~ runningScore, yend = 0, color = ~ runningScore)) +
        geom_label_repel(
            data = labelData,
            ggplot2::aes_(x = ~ x, y = ~ runningScore, label = ~ gene
            ), color = "black",
            force = 20,
            max.overlaps = 200,
            size = 5
        )
        i <- 0
        for(term in unique(gsdata$Description)) {
            idx <- which(gsdata$ymin != 0 & gsdata$Description == term)
            gsdata[idx, "ymin"] <- i
            gsdata[idx, "ymax"] <- i + 1
            i <- i + 1
        }
        p2 <- ggplot(gsdata, aes_(x = ~ x)) +
        geom_linerange(aes_(ymin = ~ ymin, ymax = ~ ymax, color = ~ Description)) +
        xlab(NULL) + ylab(NULL) + theme_classic(base_size) +
        theme(legend.position = "none",
            plot.margin = margin(t = - .1, b = 0, unit = "cm"),
            axis.ticks = element_blank(),
            axis.text = element_blank(),
            axis.line.x = element_blank()) +
        scale_x_continuous(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0))
        if(length(id) == 1) {
            v <- seq(1, sum(gsdata$position), length.out = 9)
            inv <- findInterval(rev(cumsum(gsdata$position)), v)
            if(min(inv) == 0) inv <- inv + 1
            col <- c(rev(brewer.pal(5, "Blues")), brewer.pal(5, "Reds"))
            ymin <- min(p2$data$ymin)
            yy <- max(p2$data$ymax - p2$data$ymin) * .3
            xmin <- which(! duplicated(inv))
            xmax <- xmin + as.numeric(table(inv)[as.character(unique(inv))])
            colors <- c()
            if(fancyColor) {
                colors = as.character(paletteer_c("grDevices::Harmonic", n = length(unique(inv))))
            } else {
                colors = col[unique(inv)]
            }
            d <- data.frame(ymin = ymin, ymax = yy,
                xmin = xmin,
                xmax = xmax,
                col = colors)
            p2 <- p2 + geom_rect(
                aes_(xmin = ~ xmin,
                    xmax = ~ xmax,
                    ymin = ~ ymin,
                    ymax = ~ ymax,
                    fill = ~ I(col)),
                data = d,
                alpha = .9,
                inherit.aes = FALSE)
        }
        df2 <- p$data
        df2$y <- p$data$geneList[df2$x]
        p.pos <- p + geom_segment(data = df2, aes_(x = ~ x, xend = ~ x, y = ~ y, yend = 0,
                color = ~ y)
        ) +
        scale_color_gradient2(low = "#548bab", high = "#ad3e5e", midpoint = 0) +
        theme(legend.position = "none")
        p.pos <- p.pos + ylab("Ranked List Metric") +
        xlab("Rank in Ordered Dataset") +
        theme(plot.margin = margin(t = - .1, r = .2, b = .2, l = .2, unit = "cm"))
        if(! is.null(title) && ! is.na(title) && title != "")
        p.res <- p.res + ggtitle(title) +
        theme(axis.text.x = element_blank(),
            plot.title = element_text(size = 14.5))
        if(fancyColor) {
            p.res <- p.res +
            scale_color_gradient2(low = "#1574adFF", high = "#D01556FF", mid = "#EFDC60FF",
                midpoint = 0) +
            theme(legend.position = "none")
        } else {
            p.res <- p.res +
            scale_color_gradient2(low = "#0071cc", high = "#cc3600", mid = "#cca900",
                midpoint = 0) +
            theme(legend.position = "none")
        }
        p2 <- p2 + scale_color_manual(values = "black")
        if(pvalue_table) {
            pd <- gsea_result[id, c("NES", "p.adjust", "pvalue")]
            my_gpar <- gpar(
                col = "#272643",
                fontsize = 18,
                fontfamily = "Helvetica"
            )
            if(show_pvalue) {
                p.res <- p.res + annotation_custom(
                    grob = textGrob(
                        paste("NES:", round(pd$NES, digits = 2),
                            "\n",
                            "p.value", round(pd$pvalue, digits = 4)), gp = my_gpar),
                    xmin = quantile(p.res$data$x, legendXMin),
                    xmax = quantile(p.res$data$x, legendXMax),
                    ymin = quantile(p.res$data$runningScore, legendYMin),
                    ymax = quantile(p.res$data$runningScore, legendXMax))
            } else {
                p.res <- p.res + annotation_custom(
                    grob = textGrob(
                        paste("NES:", round(pd$NES, digits = 2),
                            "\n",
                            "p.adjust", round(pd$p.adjust, digits = 4)), gp = my_gpar),
                    xmin = quantile(p.res$data$x, legendXMin),
                    xmax = quantile(p.res$data$x, legendXMax),
                    ymin = quantile(p.res$data$runningScore, legendYMin),
                    ymax = quantile(p.res$data$runningScore, legendXMax))
            }
        }
        plotlist <- list(p.res, p2)[subplots]
        if(length(subplots) == 1)
        return(plotlist[[1]] + theme(plot.margin = margin(t = .2, r = .2, b = 0,
                    l = .2, unit = "cm")))
        if(length(rel_heights) > length(subplots))
        rel_heights <- rel_heights[subplots]
        aplot::gglist(gglist = plotlist, ncol = 1, heights = rel_heights)
    }
})

# Select the original Cairo PDF exporter for scRNA and tricycle plots.
plotting_code$scrna_save_override <- quote({
    fancy_save_pic <- function(width = 5, height = 5, names = NULL, dir = "pic", plot = last_plot())
    {
        if(! dir.exists(dir)) {
            dir.create(dir)
        }
        if(is.null(names) || nchar(names) == 0) {
            timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S_%OS3")
            rand_str <- paste(sample(c(letters, LETTERS, 0:9), 6,
                    replace = TRUE), collapse = "")
            names <- paste0(dir, "/", "plot_", timestamp, "_", rand_str,
                ".pdf")
        }
        ggsave(filename = names, width = width, height = height, device = cairo_pdf, plot = plot)
    }
})

# Fig. 6I: Draw cell-type UMAP from annotated scRNA with existing UMAP.
plotting_code$scRNA_cell_91 <- quote({
    eval(plotting_code$scrna_save_override)
    library(ggplot2)
    library(viridis)
    color <- col4
    data <- as.data.frame(scRNA@reductions$umap@cell.embeddings)
    data$Cell_Type <- scRNA$Cell_Type
    axis <- ggh4x::guide_axis_truncated(
        trunc_lower = unit(0, "npc"),
        trunc_upper = unit(4, "cm")
    )
    fancy_options(repr.plot.width = 7.5, repr.plot.height = 6)
    p1 <- ggplot(data) +
    stat_density_2d(aes(x = UMAP_1, y = UMAP_2), geom = "density_2d_filled",
        linewidth = 0.2, colour = "grey", alpha = .0,
        n = 300, h = c(2, 2),
        breaks = seq(0, 0.1, length.out = 100)) +
    geom_point(aes(x = UMAP_1, y = UMAP_2, color = Cell_Type),
        size = 0.1,
        alpha = 0.8) +
    theme_void() +
    scale_y_continuous(expand = c(.1, .1), limits = c(min(data$UMAP_2 - 1), max(data$UMAP_2) + 1)) +
    scale_x_continuous(expand = c(.1, .1), limits = c(min(data$UMAP_1 - 1), max(data$UMAP_1) + 1)) +
    guides(x = axis, y = axis) +
    theme(axis.line = element_line(arrow = arrow(type = "closed"), color = "black"),
        axis.title.x = element_text(hjust = 0, size = 20),
        axis.title.y = element_text(angle = 90, hjust = 0, size = 20)) + labs(y = "UMAP2",
            x = "UMAP1") +
    scale_color_manual(values = color
    ) +
    guides(color = guide_legend(override.aes = list(size = 4))) +
    labs(color = "") +
    theme(legend.text = element_text(size = 18)) + theme(
        legend.box.margin = margin(0, 10, 0, 0)
    )
    print(p1)
    fancy_save_pic(7.5, 6, "pic/celltype_umap.pdf", plot = p1)
})

# Fig. 6I: Draw cell-type proportions from cell.prop with Species, Percentage and Cell_Type.
plotting_code$scRNA_cell_93 <- quote({
    eval(plotting_code$scrna_save_override)
    fancy_options(repr.plot.width = 4, repr.plot.height = 4)
    plot <- ggplot(cell.prop, aes(Species, Percentage, fill = Cell_Type)) +
    geom_bar(stat = "identity", position = "fill") +
    ggtitle("") +
    theme_bw() +
    guides(fill = guide_legend(title = NULL)) +
    ggtitle("") +
    theme_bw() +
    theme(axis.ticks.length = unit(0.25, 'cm')) +
    theme(axis.text.y = element_text(size = 18)) +
    theme(axis.text.x = element_text(size = 18, angle = 45, hjust = 1),
        axis.title = element_text(size = 18)) +
    theme(text = element_text(size = 18)) +
    scale_fill_manual(values = col4) +
    theme(panel.grid = element_blank()) + labs(x = "", y = "% of cells")
    print(plot)
    fancy_save_pic(4, 4, "pic/celltype_stackplot.pdf", plot = plot)
})

# Fig. 6J: Draw STEAP1 proportions from cell.prop with Timepoint, proportion and gene_col ordered 0, 0-1, 1-2, >2.
plotting_code$human_cell_64 <- quote({
    eval(plotting_code$notebook_setup)
    gene_name <- "STEAP1"
    fancy_options(repr.plot.width = 4.5, repr.plot.height = 4)
    plot <- ggplot(cell.prop, aes(Timepoint, proportion, fill = gene_col)) +
    geom_bar(stat = "identity", position = "fill") +
    scale_fill_manual(values = col7) +
    ggtitle(gene_name) +
    theme_bw() +
    theme(axis.ticks.length = unit(0.5, 'cm')) +
    theme(plot.title = element_text(size = 18)) +
    theme(axis.title.y = element_text(size = 18),
        axis.title.x = element_text(size = 0),
        axis.text.y = element_text(size = 18),
        axis.text.x = element_text(size = 18)) +
    theme(text = element_text(size = 18)) +
    guides(fill = guide_legend(title = "Expression Level"), legend.title = element_text(size = 30)) +
    theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
    print(plot)
    fancy_save_pic(4.5, 4, "pic/STEAP1_stackplot.pdf", plot = plot)
})

# Fig. 6K: Draw historical scale-limited scores from df with Group and STEAP1_pathway, using diff2$clusters for comparisons.
plotting_code$human_cell_124 <- quote({
    eval(plotting_code$notebook_setup)
    library(ggpubr)
    fancy_options(repr.plot.width = 3.7, repr.plot.height = 3.7)
    p1 = ggboxplot(df, 'Group', "STEAP1_pathway", fill = "Group")
    plot <- p1 +
    ggtitle("STEAP1 pathway") + labs(y = "Module Score") +
    theme_bw() +
    theme(axis.ticks.length = unit(0.5, 'cm')) +
    theme(axis.text.y = element_text(size = 18)) +
    theme(axis.text.x = element_text(size = 18),
        title = element_text(size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), ) +
    theme(text = element_text(size = 18)) +
    scale_fill_manual(values = col3) +
    scale_y_continuous(
        limits = c( - .6, 1.2),
    ) + theme(plot.title = element_text(size = 18)) +
    geom_signif(comparisons = list(c(names(table(diff2$clusters))[1],
                names(table(diff2$clusters))[2])),
        vjust = 0.5,
        step_increase = .5,
        map_signif_level = TRUE,
        textsize = 8) + labs(x = "") +
    guides(fill = guide_legend(title = "Group"))
    print(plot)
    fancy_save_pic(3.7, 3.7, "pic/STEAP1_pathway_boxplot.pdf", plot = plot)
})

# Fig. 6L: Draw cycle density from neurosphere_example with existing tricyclePosition and Group.
plotting_code$tricycle_cell_17 <- quote({
    eval(plotting_code$scrna_save_override)
    options(repr.plot.width = 5, repr.plot.height = 4)
    plot <- plot_ccposition_den(neurosphere_example$tricyclePosition,
        neurosphere_example$Group, 'Group',
        bw = 10, fig.title = "Kernel density of \u03b8") +
    theme_bw() +
    theme(plot.title = element_text(size = 18)) +
    theme(axis.title.y = element_text(size = 18),
        axis.title.x = element_text(size = 0),
        axis.text.y = element_text(size = 18),
        axis.text.x = element_text(size = 18)) +
    theme(text = element_text(size = 18)) +
    theme(legend.text = element_text(size = 18))
    print(plot)
    fancy_save_pic(5, 4, "pic/tricylce.pdf", plot = plot)
})

# Fig. S10J: Draw species UMAP from scRNA with existing UMAP and Species.
plotting_code$scRNA_cell_92 <- quote({
    eval(plotting_code$scrna_save_override)
    library(ggplot2)
    library(viridis)
    color <- col6
    data <- as.data.frame(scRNA@reductions$umap@cell.embeddings)
    data$Cell_Type <- scRNA$Species
    axis <- ggh4x::guide_axis_truncated(
        trunc_lower = unit(0, "npc"),
        trunc_upper = unit(4, "cm")
    )
    fancy_options(repr.plot.width = 6.5, repr.plot.height = 6)
    p1 <- ggplot(data) +
    stat_density_2d(aes(x = UMAP_1, y = UMAP_2), geom = "density_2d_filled",
        linewidth = 0.2, colour = "grey", alpha = .0,
        n = 300, h = c(2, 2),
        breaks = seq(0, 0.1, length.out = 100)) +
    geom_point(aes(x = UMAP_1, y = UMAP_2, color = Cell_Type),
        size = 0.1,
        alpha = 0.8) +
    theme_void() +
    scale_y_continuous(expand = c(.1, .1), limits = c(min(data$UMAP_2 - 1), max(data$UMAP_2) + 1)) +
    scale_x_continuous(expand = c(.1, .1), limits = c(min(data$UMAP_1 - 1), max(data$UMAP_1) + 1)) +
    guides(x = axis, y = axis) +
    theme(axis.line = element_line(arrow = arrow(type = "closed"), color = "black"),
        axis.title.x = element_text(hjust = 0, size = 20),
        axis.title.y = element_text(angle = 90, hjust = 0, size = 20)) + labs(y = "UMAP2",
            x = "UMAP1") +
    scale_color_manual(values = color
    ) +
    guides(color = guide_legend(override.aes = list(size = 4))) +
    labs(color = "") +
    theme(legend.text = element_text(size = 18)) + theme(
        legend.box.margin = margin(0, 10, 0, 0)
    )
    print(p1)
    fancy_save_pic(6.5, 6, "pic/species_umap.pdf", plot = p1)
})

# Fig. S10K: Draw marker expression from scRNA with Cell_Type.
plotting_code$scRNA_cell_90 <- quote({
    eval(plotting_code$scrna_save_override)
    SpatialColors <- utils::getFromNamespace("SpatialColors", "Seurat")
    cell_typist_gene <- c(
        "EPCAM", "CDH1", "TACSTD2",
        "CDH5", "PECAM1", "SELE",
        "COL3A1", "DCN", "ACTA2",
        "CD14", "IL1B", "CD74"
    )
    options(repr.plot.width = 9.5, repr.plot.height = 4)
    plot <- DotPlot(scRNA, features = cell_typist_gene, group.by = "Cell_Type", cols = c("#006eaf",
            "#ff9999")) +
    theme(axis.text.y = element_text(size = 18)) +
    theme(axis.text.x = element_text(size = 18, angle = 45, hjust = 1),
        axis.title = element_text(size = 18)) +
    theme(text = element_text(size = 18)) +
    guides(fill = guide_legend(title = "")) +
    theme(legend.position = "right", legend.box = "vertical", legend.margin = margin()) + scale_color_viridis() +
    scale_color_gradientn(
        breaks = c(0, 1),
        colors = SpatialColors(n = 100),
        guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", title.hjust = 0,
            order = 1)
    ) + labs(x = "", y = "")
    print(plot)
    fancy_save_pic(9.5, 4, "pic/markers_dotplot.pdf", plot = plot)
})

# Fig. S10L: Draw tumor-marker expression from scRNA with Cell_Type and available genes.
plotting_code$scRNA_cell_85 <- quote({
    eval(plotting_code$scrna_save_override)
    cell_typist_gene <- c(
        "UBASH3B",
        "TMPRSS2",
        "ERG",
        "BRCA1",
        "BRCA2",
        "SNHG12",
        "AR",
        "RB1",
        "ZIC2",
        "RAMP1"
    )
    fancy_options(repr.plot.width = 6, repr.plot.height = 5)
    plot <- DotPlot(scRNA, features = cell_typist_gene, group.by = "Cell_Type", cols = c("#006eaf",
            "#ff9999")) + coord_flip() +
    theme(axis.text.y = element_text(size = 18)) +
    theme(axis.text.x = element_text(size = 18, angle = 45, hjust = 1),
        axis.title = element_text(size = 18)) +
    theme(text = element_text(size = 18)) +
    guides(fill = guide_legend(title = NULL)) +
    scale_fill_manual(values = c("#8b3876", "#9b97b3", "#c69f70", "#d08888", "#a7a54e",
            "#ccaaa5",
            "#8daaba", "#cc7c14", "#8dafa4", "#467793", "#126c9f", "#d4a0c7",
            "#91c8ca", "#b6cc9b")) + labs(y = "")
    print(plot)
    fancy_save_pic(6, 5, "pic/tumor_markers_dotplot.pdf", plot = plot)
})

# Fig. S10M: Draw STEAP1 expression from data with STEAP1 and Group using external_withinstats.
plotting_code$human_cell_80 <- quote({
    eval(plotting_code$notebook_setup)
    eval(plotting_code$external_withinstats)
    gene <- "STEAP1"
    fancy_options(repr.plot.width = 2.7, repr.plot.height = 4)
    plot <- fancyWithinstats(data, gene,
        "Group",
        use_sig_marker = TRUE,
        draw_segment_line = FALSE,
        dot_size = 1,
        vjust = - 2) +
    theme(axis.text.x = element_text(size = 18, hjust = 1)) + labs(y = "Expression level") +
    theme(axis.title.y = element_text(size = 18))
    print(plot)
    fancy_save_pic(2.7, 4, "pic/STEAP1_barplot.pdf", plot = plot)
})

# Fig. S10N: Draw ten KEGG terms from ekegg_ALL results with Description, p.adjust and Count.
plotting_code$human_cell_147 <- quote({
    eval(plotting_code$notebook_setup)
    library(ggplot2)
    library(grid)
    df <- ekegg_ALL@result[1:10, ]
    df$logP <- - log10(df$p.adjust)
    df <- df[order(df$logP, decreasing = TRUE), ]
    logP_max <- max(df$logP) * 1.1
    count_max <- max(df$Count)
    df$Count_scaled <- df$Count / count_max * logP_max
    fancy_options(repr.plot.width = 7, repr.plot.height = 5)
    plot <- ggplot(df, aes(x = reorder(Description, logP))) +
    geom_bar(aes(y = logP), stat = "identity", fill = col7[9], width = 0.7) +
    geom_line(aes(y = Count_scaled), color = "#1C5D99", size = 1.2, group = 1) +
    geom_point(aes(y = Count_scaled), color = "#1C5D99", size = 3, shape = 21, fill = "white",
        stroke = 1.2) +
    coord_flip(clip = "off") +
    xlab("") +
    ylab("-log10(P.adjust)") +
    ggtitle("The KEGG Enrichment Analysis") +
    scale_y_continuous(
        name = "-log10(P.adjust)",
        limits = c(0, logP_max),
        expand = c(0, 0),
        breaks = pretty(c(0, logP_max), n = 2),
        sec.axis = sec_axis(
            trans = ~ . * count_max / logP_max,
            name = "Count",
            breaks = pretty(c(0, count_max), n = 3)
        )
    ) +
    theme_minimal(base_size = 18) +
    theme(
        axis.text.y = element_text(size = 18),
        axis.text.x = element_text(size = 16),
        axis.title.y.left = element_text(size = 14),
        axis.title.y.right = element_text(size = 14),
        plot.title = element_text(size = 18, hjust = 1),
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "none",
        plot.margin = unit(c(1, 3.5, 1, 1), "lines")
    )
    print(plot)
    fancy_save_pic(7, 5, "pic/degs_kegg_barplot.pdf", plot = plot)
})

# Fig. S10O: Draw DE points and labels from cluster_mono_2vs4_deg_markers with names, Difference and avg_log2FC.
plotting_code$human_cell_154 <- quote({
    eval(plotting_code$notebook_setup)
    options(repr.plot.width = 6, repr.plot.height = 5)
    repels <- cluster_mono_2vs4_deg_markers %>% dplyr::filter(names %in% fancy_strsplit("SKP1/HDAC2/MCM3/YWHAG/DBF4/MCM7/ATRX/SMC1A/STAG2/YWHAZ/PPP2CB/RAD21/PRKDC/MYC/GADD45G/E2F3/ORC3/PTTG1/CUL1/MCM4/CDC26/ORC5/CCNH/E2F5/CCNE2/PPP2R5D/MAD2L1BP/CCND3/ABL1/FBXO5"))
    plot <- ggplot(cluster_mono_2vs4_deg_markers
        , aes(x = 100 * Difference, y = avg_log2FC)) +
    geom_point(data = cluster_mono_2vs4_deg_markers,
        aes(x = 100 * Difference, y = avg_log2FC), color = "black",
        size = 2 + .5, alpha = 1) + geom_point(size = 2,
        aes(color = avg_log2FC)) +
    geom_text_repel(data = repels,
        aes(label = names), segment.size = 0.3, size = 5, point.padding = 0.3,
        nudge_y = sample(0:1, dim(repels)[1], replace = TRUE),
        segment.color = 'grey50',
        bg.color = 'white',
        bg.r = 0.15) + geom_vline(xintercept = 0,
        linetype = 2) + geom_hline(yintercept = 0, linetype = 2) + theme_bw() +
    theme(axis.text = element_text(size = 18),
        axis.title = element_text(size = 18)) +
    scale_color_gradientn(
        name = "log2FC",
        colors = rev(brewer.pal(n = 11, name = "RdBu")),
        values = rescale(unique(c(min(c(cluster_mono_2vs4_deg_markers[, "avg_log2FC"],
                            0), na.rm = TRUE), 0,
                    max(cluster_mono_2vs4_deg_markers[, "avg_log2FC"], na.rm = TRUE)))),
        guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", title.hjust = 0,
            order = 1)
    ) +
    theme(
        panel.grid = element_blank(),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18)) + xlab("Difference")
    print(plot)
    fancy_save_pic(6, 5, "pic/DEGs_volcano.pdf", plot = plot)
})

# Fig. S10P: Draw existing AUC from diff2 with clusters and the KEGG_CELL_CYCLE column named by target.
plotting_code$human_cell_170 <- quote({
    eval(plotting_code$notebook_setup)
    diff3 <- diff2
    diff3[, target] <- as.numeric(diff3[, target])
    diff3[, target] <- round(diff3[, target], 4)
    diff3$clusters <- factor(x = diff3$clusters, levels = names(table(diff3$clusters)))
    library(ggpubr)
    fancy_options(repr.plot.width = 3.7, repr.plot.height = 3.7)
    p1 = ggboxplot(diff3, 'clusters', target, fill = "clusters")
    plot <- p1 +
    ggtitle(target) + labs(y = "AUC Score") +
    theme_bw() +
    theme(axis.ticks.length = unit(0.5, 'cm')) +
    theme(axis.text.y = element_text(size = 18)) +
    theme(axis.text.x = element_text(size = 18),
        title = element_text(size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), ) +
    theme(text = element_text(size = 18)) +
    scale_fill_manual(values = col3) +
    scale_y_continuous(
        limits = c(0., .3),
    ) + theme(plot.title = element_text(size = 18)) +
    geom_signif(comparisons = list(c(names(table(diff2$clusters))[1],
                names(table(diff2$clusters))[2])),
        vjust = 0.5,
        step_increase = .5,
        map_signif_level = TRUE,
        textsize = 8) + labs(x = "") +
    guides(fill = guide_legend(title = "Group"))
    print(plot)
    fancy_save_pic(3.7, 3.7, "pic/cell_cycle_auc.pdf", plot = plot)
})

# Fig. S10Q: Draw GO:2000045 from existing gsea_go_result using external_gsea_go.
plotting_code$human_cell_163 <- quote({
    eval(plotting_code$notebook_setup)
    eval(plotting_code$external_gsea_go)
    fancy_options(repr.plot.width = 6, repr.plot.height = 4)
    id <- "GO:2000045"
    plot <- fancyGSEA_GO(gsea_go_result, id, titlesize = 13, strsplit(gsea_go_result[gsea_go_result@result$ID ==
                id, ]$core_enrichment, "/")[[1]][sample(1:10, 5)],
        legendXMin = .1,
        legendXMax = .3,
        legendYMin = 1,
        legendYMax = 1)
    print(plot)
    fancy_save_pic(6, 4, "pic/GSEA_GO2000045.pdf", plot = plot)
})


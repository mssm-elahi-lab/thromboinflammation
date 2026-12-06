# Diverging palette (yellow to blue)
diverging_palette = sns.diverging_palette(60, 240, s=70, l=65, as_cmap=True)

color_dict = {
    "Upregulation": {
        "hex": "#F4D03F",  # Soft yellow
        "rgb": (244/255, 208/255, 63/255),
        "rgb_255": (244, 208, 63)
    },
    "Downregulation": {
        "hex": "#5DADE2",  # Light blue
        "rgb": (93/255, 173/255, 226/255),
        "rgb_255": (93, 173, 226)
    },
    "Validation": {
        "hex": "#F98133",
        "rgb": (249/255, 129/255, 51/255),
        "rgb_255": (249, 129, 51)
    },
    "Discovery": {
        "hex": "#9f89c1",
        "rgb": (159/255, 137/255, 193/255),
        "rgb_255": (159, 137, 193)
    },
    "Mediator": {
        "hex": "#00c697",
        "rgb": (0/255, 198/255, 151/255),
        "rgb_255": (0, 198, 151)
    }
}
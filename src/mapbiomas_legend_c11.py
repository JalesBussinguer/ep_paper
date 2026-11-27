"""
Legenda da Coleção 11 do MapBiomas (30 m) para o cruzamento dos destinos.

Fonte: "Códigos das classes da legenda da Coleção 11 do MapBiomas Brasil",
tabela publicada em 13/08/2026 (MapBiomas Brasil):
https://brasil.mapbiomas.org/wp-content/uploads/sites/3/2026/08/CodigosDeLegenda_LegendCodes_MapBiomas_Brazil_Collection11_PDF.pdf
Os códigos foram lidos do PDF oficial e não de memória; reconferir se a legenda
for revisada.
"""

SOY = 39
OTHER_TEMPORARY = {20: "Cana", 40: "Arroz", 62: "Algodão (beta)", 41: "Outras lavouras temporárias"}
PERENNIAL = {36: "Lavoura perene (nível 3.2.2)", 46: "Café", 47: "Citrus", 35: "Dendê", 48: "Outras lavouras perenes"}
PASTURE = 15
MOSAIC = 21
PLANTATION = 9
NATURAL = (3, 6, 4, 7, 5, 49, 12, 77, 11, 84, 50, 32, 29)

LABEL_SOY = "Soja"
LABEL_TEMPORARY = "Outras lavouras temporárias"
LABEL_PERENNIAL = "Lavouras perenes"
LABEL_PASTURE = "Pastagem"
LABEL_MOSAIC = "Mosaico de usos"
LABEL_NATURAL = "Vegetação natural (C11)"
LABEL_OTHER = "Outras classes"
LABEL_UNAVAILABLE = "Sem C11 (ano não disponível)"

DESTINATION_LABELS = [
    LABEL_SOY, LABEL_TEMPORARY, LABEL_PERENNIAL, LABEL_PASTURE, LABEL_MOSAIC, LABEL_NATURAL, LABEL_OTHER,
]
UNAVAILABLE_CODE = 255


def label_for_code(code):
    if code == SOY:
        return LABEL_SOY
    if code in OTHER_TEMPORARY:
        return LABEL_TEMPORARY
    if code in PERENNIAL:
        return LABEL_PERENNIAL
    if code == PASTURE:
        return LABEL_PASTURE
    if code == MOSAIC:
        return LABEL_MOSAIC
    if code in NATURAL:
        return LABEL_NATURAL
    if code == UNAVAILABLE_CODE:
        return LABEL_UNAVAILABLE
    return LABEL_OTHER


def label_lookup():
    """Vetor de 256 posições: código C11 -> rótulo de destino."""
    import numpy as np

    return np.array([label_for_code(code) for code in range(256)], dtype=object)

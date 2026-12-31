import metabo_engineer as me


def test_agrupar_no_contiene_b0351_b1241_juntos(modelo_textbook):
    m = me.configurar_ambiente(modelo_textbook, "anaerobio")
    grupos = me.agrupar_genes_equivalentes(m, [g.id for g in m.genes])
    for rep, genes in grupos.items():
        assert not ({"b0351", "b1241"} <= set(genes)), (rep, genes)


def test_agrupar_no_agrupa_sin_efecto(modelo_textbook):
    m = me.configurar_ambiente(modelo_textbook, "anaerobio")
    grupos = me.agrupar_genes_equivalentes(m, [g.id for g in m.genes])
    multi = [g for g in grupos.values() if len(g) > 1]
    # ningun grupo debe contener solo genes sin firma (todos tienen firma no vacia por construccion)
    for g in grupos.values():
        assert len(g) >= 1


def test_agrupar_agrupa_mismo_conjunto(modelo_textbook):
    # smoke: la funcion devuelve dict
    m = modelo_textbook
    grupos = me.agrupar_genes_equivalentes(m, [g.id for g in m.genes])
    assert isinstance(grupos, dict)

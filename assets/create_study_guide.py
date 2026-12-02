"""Script to generate the comprehensive DAA defense study guide in .docx format."""

import docx
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from pathlib import Path


def set_cell_background(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement('w:shd')
    shd.set(qn('w:val'), 'clear')
    shd.set(qn('w:color'), 'auto')
    shd.set(qn('w:fill'), fill_hex)
    tcPr.append(shd)


def set_cell_margins(cell, top=100, bottom=100, left=150, right=150):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement('w:tcMar')
    for m, val in [('top', top), ('bottom', bottom), ('left', left), ('right', right)]:
        node = OxmlElement(f'w:{m}')
        node.set(qn('w:w'), str(val))
        node.set(qn('w:type'), 'dxa')
        tcMar.append(node)
    tcPr.append(tcMar)


def create_study_guide():
    doc = docx.Document()

    # Page Margins
    for section in doc.sections:
        section.top_margin = Inches(0.8)
        section.bottom_margin = Inches(0.8)
        section.left_margin = Inches(0.8)
        section.right_margin = Inches(0.8)

    # Styles
    COLOR_PRIMARY = RGBColor(24, 76, 120)     # Navy Blue
    COLOR_SECONDARY = RGBColor(41, 128, 185) # Slate Blue
    COLOR_DARK = RGBColor(44, 62, 80)        # Dark Charcoal
    COLOR_HIGHLIGHT = RGBColor(192, 57, 43)  # Crimson Red

    # Document Header / Title
    title_p = doc.add_paragraph()
    title_p.paragraph_format.space_before = Pt(0)
    title_p.paragraph_format.space_after = Pt(4)
    title_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run_subj = title_p.add_run("UNIVERSITETI I PRISHTINËS — FIEK\nLËNDA: DIZAJNIMI DHE ANALIZA E ALGORITMEVE (DAA)\n")
    run_subj.font.name = "Calibri"
    run_subj.font.size = Pt(11)
    run_subj.font.bold = True
    run_subj.font.color.rgb = COLOR_SECONDARY

    run_title = title_p.add_run("UDHËZUES I PLOTË PËR MBROJTJEN E PROJEKTIT\n")
    run_title.font.name = "Calibri"
    run_title.font.size = Pt(20)
    run_title.font.bold = True
    run_title.font.color.rgb = COLOR_PRIMARY

    run_sub = title_p.add_run("Tema: AI-Based Protein Structure Prediction and Optimization (HP Lattice Model)\nStudenti: Leonis Morina\n")
    run_sub.font.name = "Calibri"
    run_sub.font.size = Pt(12)
    run_sub.font.italic = True
    run_sub.font.color.rgb = COLOR_DARK

    # Horizontal Divider Line
    div_p = doc.add_paragraph()
    div_p.paragraph_format.space_after = Pt(12)
    pBdr = OxmlElement('w:pBdr')
    bottom = OxmlElement('w:bottom')
    bottom.set(qn('w:val'), 'single')
    bottom.set(qn('w:sz'), '12')
    bottom.set(qn('w:space'), '1')
    bottom.set(qn('w:color'), '184C78')
    pBdr.append(bottom)
    div_p._p.get_or_add_pPr().append(pBdr)

    def add_h1(text):
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(14)
        p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.keep_with_next = True
        run = p.add_run(text)
        run.font.name = "Calibri"
        run.font.size = Pt(14)
        run.font.bold = True
        run.font.color.rgb = COLOR_PRIMARY
        return p

    def add_h2(text):
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(10)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.keep_with_next = True
        run = p.add_run(text)
        run.font.name = "Calibri"
        run.font.size = Pt(12)
        run.font.bold = True
        run.font.color.rgb = COLOR_SECONDARY
        return p

    def add_p(text, bold_prefix=None, italic=False):
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.line_spacing = 1.15
        if bold_prefix:
            bp = p.add_run(bold_prefix)
            bp.font.name = "Calibri"
            bp.font.size = Pt(10.5)
            bp.font.bold = True
            bp.font.color.rgb = COLOR_DARK
        run = p.add_run(text)
        run.font.name = "Calibri"
        run.font.size = Pt(10.5)
        run.font.italic = italic
        run.font.color.rgb = COLOR_DARK
        return p

    def add_callout(title, text):
        tbl = doc.add_table(rows=1, cols=1)
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tbl.autofit = False
        cell = tbl.cell(0, 0)
        cell.width = Inches(6.8)
        set_cell_background(cell, "EBF5FB")
        set_cell_margins(cell, top=120, bottom=120, left=180, right=180)
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(2)
        r_t = p.add_run(f"★ {title}\n")
        r_t.font.name = "Calibri"
        r_t.font.size = Pt(11)
        r_t.font.bold = True
        r_t.font.color.rgb = COLOR_PRIMARY
        r_b = p.add_run(text)
        r_b.font.name = "Calibri"
        r_b.font.size = Pt(10)
        r_b.font.color.rgb = COLOR_DARK
        p_after = doc.add_paragraph()
        p_after.paragraph_format.space_before = Pt(0)
        p_after.paragraph_format.space_after = Pt(4)

    # -------------------------------------------------------------
    # SECTION 1: ELEVATOR PITCH
    # -------------------------------------------------------------
    add_h1("1. PËRMBLEDHJA EKZEKUTIVE (PREZANTIMI NË 1 MINUTË)")
    add_callout(
        "Fjalimi yt hyrës para profesorit (Mësoje këtë përmendësh):",
        "\"Profesor, projekti im trajton parashikimin dhe optimizimin e strukturës 2D të proteinave në modelin HP të Dill-it. "
        "Meqenëse gjetja e konformacionit me energji minimale në rrjetë është problem NP-plotë me rritje eksponenciale 3^(n-2), "
        "kemi implementuar dhe krahasuar 5 algoritme kërkimi plus një baseline të rastësishëm: Beam Search, Branch & Bound ekzakt me kufi të pranueshëm (pariteti + shkalla e nyjes), "
        "Simulated Annealing me lëvizje pivot dhe pull, Algoritëm Gjenetik, dhe një hibrid GA → Beam Search → SA, sipas pipeline-it të sugjeruar në detyrë. "
        "Për të ulur hapësirën e kërkimit përdorëm lëvizje relative (heqin rrotullimet), thyerjen e simetrisë pasqyrore, krasitjen e përplasjeve dhe kufirin e paritetit bipartit. "
        "Branch & Bound është i vetmi që e PROVON optimumin: -8 për n = 18, pas vetëm 32 mijë nyjesh nga rreth 22 milionë sekuenca; dhe për n = 24 gjen -9, optimumin e njohur në literaturë. "
        "Hibridi ka energjinë mesatare më të mirë ndër heuristikat në të 5 gjatësitë, me devijim standard 0, dhe te n = 18 gjen gjithmonë optimumin. Çdo algoritëm i rastësishëm u testua me 5 seed.\""
    )

    # -------------------------------------------------------------
    # SECTION 2: TEORIA DHE MODELI
    # -------------------------------------------------------------
    add_h1("2. BAZA TEORIKE DHE MODELI MATEMATIKOR")
    add_p("Modeli HP i propozuar nga Ken Dill (1985) është modeli standard në bioinformatikë për studimin e palosjes së proteinave pa u futur në llogaritje të rënda atomike kuantike.", bold_prefix="Çfarë është Modeli HP? ")
    add_p("20 aminoacidet ndahen në dy kategori bazë:\n"
          "• H (Hydrophobic - Jo-polare): Alanina, Valina, Leucina, Izoleucina, etj. Nuk e duan ujin dhe preferojnë të mblidhen në bërthamën e brendshme të proteinës.\n"
          "• P (Polar - Hidrofilike): Aminoacidet e ngarkuara ose polare. Preferojnë të dalin në sipërfaqe në kontakt me tretësin (ujin).", bold_prefix="Ndarja e Aminoacideve: ")
    add_p("Struktura paraqitet si një ecje vetë-shmangëse (Self-Avoiding Walk - SAW) në një rrjetë 2D katrore (Z²). "
          "Dy kushtet kryesore janë:\n"
          "1. Vazhdimësia e zinxhirit: Distanca Manhattan midis aminoacideve fqinje në sekuencë duhet të jetë ekzaktësisht 1: |x(i+1) - x(i)| + |y(i+1) - y(i)| = 1.\n"
          "2. Përjashtimi vëllimor (pa përplasje): Asnjë dy aminoacide nuk mund të zënë të njëjtën koordinatë (p_i != p_j për çdo i != j).", bold_prefix="Kufizimet e Rrjetës 2D (Lattice Constraints): ")
    add_p("E(S) = - (Numri i kontakteve topologjike H-H jo-konsekutivë). "
          "Një kontakt ndodh kur dy aminoacide H që nuk janë fqinj të drejtpërdrejtë në varg (|i - j| > 1), ndodhen në distancë Manhattan 1 në rrjetë. "
          "Çdo kontakt i tillë liron energji dhe e stabilizon strukturën me -1.0. Qëllimi është MINIMIZIMI i energjisë (pra sa më negative).", bold_prefix="Funksioni i Energjisë (Fitness): ")

    add_callout(
        "Koncept Kyç DAA: Vetia e Paritetit Bipartit (Bipartite Parity Property)",
        "Rrjeta katrore 2D është një graf bipartit: koordinatat ndryshojnë paritetin (x+y mod 2) në çdo hap. "
        "Teoremë: Dy mbetje mund të jenë fqinje në rrjetë VETËM nëse indekset e tyre në sekuencë kanë paritet të kundërt (|i - j| është numër TEK)! "
        "Dy aminoacide H me diferencë indeksi ÇIFT nuk mund të preken kurrë në rrjetë 2D. "
        "Ne e përdorim këtë teoremë për të llogaritur Kufirin Teorik të Energjisë (Lower Bound) dhe për të krasitur degët e pemës në Branch & Bound!"
    )

    # -------------------------------------------------------------
    # SECTION 3: KOMPLEKSITETI DHE REDUKTIMI I HAPËSIRËS
    # -------------------------------------------------------------
    add_h1("3. ANALIZA E KOMPLEKSITETIT (ZEMRA E LËNDËS DAA)")
    add_p("Crescenzi et al. (1998) vërtetuan se gjetja e palosjes optimale në modelin HP në rrjetë 2D është NP-plotë (NP-complete); Berger dhe Leighton (1998) e vërtetuan për rrjetën 3D. "
          "Kjo provon teorikisht se nuk ekziston asnjë algoritëm në kohë polinomiale O(n^k) që gjen zgjidhjen optimale në rastin e përgjithshëm.", bold_prefix="NP-Completeness: ")
    add_p("Nëse një proteinë me gjatësi n do të kërkohej me forcë brutale (exhaustive search), me 4 drejtime (U, D, L, R) kemi 4^(n-1) gjendje. "
          "Duke eliminuar kthimin mbrapa 180°, kemi 3^(n-2) ecje. Për n=36 mbetje, 3^34 është mbi 1.6 x 10^16 gjendje! "
          "Ky shpërthim eksponencial quhet në biologji 'Paradoksi i Levinthal-it'. Kjo justifikon domosdoshmërinë e algoritmeve tona euristike dhe metaheuristike.", bold_prefix="Eksplodimi Eksponencial & Paradoksi i Levinthal-it: ")

    add_h2("Teknikat e Reduktimit të Hapësirës së Kërkimit (Search-Space Reduction):")
    add_p("1. Përdorimi i Lëvizjeve Relative ('F': Drejt, 'L': Majtas, 'R': Djathtas) në vend të absoluteve ('U', 'D', 'L', 'R'). "
          "Kjo eliminon plotësisht simetritë rrotulluese 4-fishe (0°, 90°, 180°, 270°) dhe redukton faktorin e degëzimit nga 4 në 3.\n"
          "2. Thyerja e simetrisë pasqyrore: kthesa e parë që nuk është F duhet të jetë L (çdo palosje që nis me R është pasqyrim i një palosjeje që nis me L), kështu që pema përgjysmohet.\n"
          "3. Kufiri i pranueshëm në Branch & Bound: UB = kontaktet aktuale + Σ cap(j) për mbetjet e mbetura (maksimumi 2 kontakte me mbetje të mëparshme, 3 për të fundit, dhe jo më shumë se mbetjet H me paritet të kundërt). Nëse UB <= zgjidhja më e mirë, e gjithë dega pritet. Te n = 24 kufiri preu 473,709 degë.\n"
          "4. Krasitja e përplasjeve O(1): me hash set, degët me vetë-përplasje eliminohen pa u vlerësuar.\n"
          "5. Prerja e beam-it (vetëm te Beam Search): mbahen vetëm 40 degët më të mira. KUJDES: kjo NUK është reduktim i sigurt dhe mund ta humbasë optimumin.")

    # -------------------------------------------------------------
    # SECTION 4: TË 5 ALGORITMET
    # -------------------------------------------------------------
    add_h1("4. ALGORITMET: IDEJA DHE KOMPLEKSITETI")

    add_h2("A) Baseline: Monte Carlo Random Search")
    add_p("Gjeneron S ecje të rastësishme vetë-shmangëse dhe mban atë me energjinë më të ulët.", bold_prefix="Ideja: ")
    add_p("Koha: O(S · n), ku S është numri i mostrave (200) dhe n gjatësia e proteinës. Hapësira: O(n) për koordinatat.", bold_prefix="Kompleksiteti: ")

    add_h2("B) Algoritmi 1: Beam Search")
    add_p("Ndërtim i proteinës nivel pas niveli. Në çdo nivel çdo degë zgjerohet me F/L/R, priten përplasjet dhe simetria pasqyrore, "
          "dhe mbahen vetëm W = 40 degët më të mira sipas H = 10·kontakte - 0.1·R_g².", bold_prefix="Ideja: ")
    add_p("Koha: O(W · n²), sepse kemi n nivele, 3W fëmijë në çdo nivel dhe O(n) për R_g². Hapësira: O(W · n).", bold_prefix="Kompleksiteti: ")
    add_p("Nuk ka garanci optimaliteti: te n = 18 gjen -6, ndërsa optimumi i provuar është -8. Megjithatë është shumë i shpejtë (0.84 s për n = 50) dhe gjeti energjinë më të mirë te n = 36 dhe n = 50.", bold_prefix="Performanca: ")

    add_h2("B2) Algoritmi 2: Branch & Bound ekzakt (DFS me kufi të pranueshëm)")
    add_p("Kërkim në thellësi mbi të njëjtën pemë. Nis me zgjidhjen e Beam Search si 'incumbent'. Fëmijët renditen sipas kontakteve që fitojnë menjëherë. "
          "Një degë pritet VETËM kur kufiri optimist UB = kontaktet + future[k] (i kufizuar edhe nga kufiri global i paritetit) nuk e kalon dot incumbent-in. "
          "Kufiri është i pranueshëm (admissible): nuk e nënvlerëson kurrë atë që mund të arrihet, prandaj optimumi nuk humbet kurrë. Kjo është testuar kundrejt numërimit të plotë.", bold_prefix="Ideja: ")
    add_p("Rasti më i keq: O(3^(n-2)) nyje, me O(1) punë për nyje. Hapësira: O(n) për rrugën e rekursionit. Buxheti është 300,000 nyje: nëse kërkimi mbaron brenda buxhetit, rezultati është i PROVUAR optimal.", bold_prefix="Kompleksiteti: ")
    add_p("Provon -5 për n = 12 dhe -8 për n = 18 (1.0 s, 32,305 nyje). Te n = 24 gjen -9, optimumin e njohur, por nuk e provon dot sepse kufiri i paritetit (-11) është shumë i lirshëm. Nga n = 24 e lart e përdor gjithë buxhetin (10–16 s), dhe këtu shihet rritja eksponenciale.", bold_prefix="Performanca: ")

    add_h2("C) Algoritmi 3: Simulated Annealing (Metropolis-Hastings)")
    add_p("Kërkim lokal stokastik që nis nga një temperaturë e lartë T_0 dhe ftohet gradualisht me T = α·T (α=0.98). "
          "Lëvizjet modifikuese janë: 35% Pivot (rrotullim 90°/180° i bishtit rreth një nyje, kërcim i madh), 50% Pull Move (mbetja i kalon në një qelizë të lirë diagonale dhe pjesa tjetër e zinxhirit e ndjek; punon edhe brenda palosjeve kompakte) dhe 15% Corner-Flip. "
          "Nëse ΔE <= 0 lëvizja pranohet; nëse ΔE > 0 pranohet me probabilitet P = exp(-ΔE / T).", bold_prefix="Ideja: ")
    add_p("Koha: O(K · n), ku K është numri total i iteracioneve të temperaturës. Hapësira: O(n) për ruajtjen e konformacionit aktual dhe kandidat.", bold_prefix="Kompleksiteti: ")
    add_p("Pivot-i jep kërcime të mëdha, por brenda një palosjeje kompakte pothuajse çdo rrotullim përplaset. Pull move-t e zgjidhin këtë: me to SA u përmirësua nga -5.8 në -7.6 (n = 18) dhe nga -10.8 në -12.4 (n = 50), me të njëjtin numër propozimesh.", bold_prefix="Pse pull moves? ")

    add_h2("D) Algoritmi 4: Genetic Algorithm (GA)")
    add_p("Popullatë me P=50 individë ku çdo individ përfaqësohet nga një kromozom i lëvizjeve relative (F, L, R). "
          "Përdor përzgjedhje me turnir (k=3), 1-point crossover, mutacion me probabilitet 15%, dhe Elitizëm (2 individët më të mirë ruhen pa ndryshim). "
          "Për të udhëhequr kërkimin drejt ecjeve valide, konformacionet me përplasje ndëshkohen me penalizim të rëndë fitness-i.", bold_prefix="Ideja: ")
    add_p("Koha: O(G · P · n), ku G është numri i gjeneratave (60), P madhësia e popullatës (50). Hapësira: O(P · n).", bold_prefix="Kompleksiteti: ")

    add_h2("E) Algoritmi 5 (Avancuar): Hibridi GA → Beam Search → Simulated Annealing")
    add_p("Pipeline-i i sugjeruar në detyrë: (1) GA (P = 40, G = 35) jep kandidatë nga shumë basene të ndryshme; (2) Beam Search (W = 40) shton palosje kompakte; "
          "(3) bashkohen, hiqen dublikatat dhe mbahen 3 kandidatët me energjinë më të ulët; (4) SA me pivot + pull + corner nis nga secili kandidat (T0 = 2), me të njëjtin buxhet total si SA e thjeshtë (6840 propozime).", bold_prefix="Ideja: ")
    add_p("Koha: O(G·P·n + W·n² + K·n). Hapësira: O(P·n + W·n).", bold_prefix="Kompleksiteti: ")
    add_p("Mesatarja më e mirë ndër heuristikat në të 5 gjatësitë, me devijim standard 0. Te n = 18 gjen gjithmonë optimumin -8. Nuk është kurrë më keq se Beam Search, sepse zgjidhja e Beam-it është një nga pikënisjet. Kostoja: rreth 2.4 herë koha e SA-së (1.65 s kundrejt 0.70 s te n = 50). "
          "Versioni i parë (GA → SA e shkurtër, vetëm me pivot) ishte më keq se SA e thjeshtë. Pas ridizajnimit, hibridi i përmirëson komponentët e vet.", bold_prefix="Rezultati: ")

    # -------------------------------------------------------------
    # SECTION 5: REZULTATET DHE TABELA KRAHASUESE
    # -------------------------------------------------------------
    add_h1("5. REZULTATET EKSPERIMENTALE DHE ANALIZA")
    add_p("Eksperimentet u kryen në 5 gjatësi (n = 12, 18, 24, 36, 50). Algoritmet e rastësishme u ekzekutuan me 5 seed (0–4): tabela tregon mesataren, në kllapa më të mirën, dhe devijimin standard. "
          "Beam Search dhe B&B janë deterministë, prandaj ekzekutohen një herë. (Opt) = optimum i provuar nga B&B. Tabela e plotë është te README dhe results/metrics.csv.\n"
          "• n = 12: HPHPPHHPHPPH (kufiri -5)\n"
          "• n = 18: HPHPPHHPHPPHPHHPPH (kufiri -9, optimumi i provuar -8)\n"
          "• n = 24: HHPPHPPHPPHPPHPPHPPHPPHH (kufiri -11, optimumi i njohur -9)\n"
          "• n = 50: varg i rastësishëm (kufiri -16)")

    # Table of results
    headers = ["Algoritmi", "Instanca", "E mesatare (më e mira)", "Std", "Koha (s)", "Memory (MB)", "Krasitja (%)", "Prerje nga kufiri"]
    data_rows = [
        ["Baseline", "n = 12", "-3.6 (-4)", "0.49", "0.04 s", "0.01 MB", "0.0 %", "0"],
        ["Beam Search", "n = 12", "-5.0", "0.0", "0.06 s", "0.17 MB", "38.28 %", "0"],
        ["Branch & Bound", "n = 12", "-5.0 (Opt)", "0.0", "0.06 s", "0.12 MB", "38.33 %", "0"],
        ["Simulated Annealing", "n = 12", "-4.8 (-5)", "0.4", "0.35 s", "0.01 MB", "36.15 %", "0"],
        ["Genetic Algorithm", "n = 12", "-4.8 (-5)", "0.4", "0.46 s", "0.06 MB", "19.1 %", "0"],
        ["Hybrid GA-Beam-SA", "n = 12", "-5.0 (-5)", "0.0", "0.58 s", "0.12 MB", "34.77 %", "0"],
        ["Baseline", "n = 18", "-5.0 (-6)", "0.63", "0.05 s", "0.00 MB", "0.0 %", "0"],
        ["Beam Search", "n = 18", "-6.0", "0.0", "0.11 s", "0.12 MB", "39.12 %", "0"],
        ["Branch & Bound", "n = 18", "-8.0 (Opt)", "0.0", "1.27 s", "0.12 MB", "65.99 %", "51142"],
        ["Simulated Annealing", "n = 18", "-7.6 (-8)", "0.49", "0.37 s", "0.01 MB", "37.77 %", "0"],
        ["Genetic Algorithm", "n = 18", "-5.6 (-6)", "0.49", "0.49 s", "0.07 MB", "28.74 %", "0"],
        ["Hybrid GA-Beam-SA", "n = 18", "-8.0 (-8)", "0.0", "0.68 s", "0.13 MB", "37.66 %", "0"],
        ["Baseline", "n = 24", "-4.6 (-5)", "0.49", "0.07 s", "0.01 MB", "0.0 %", "0"],
        ["Beam Search", "n = 24", "-8.0", "0.0", "0.17 s", "0.20 MB", "39.41 %", "0"],
        ["Branch & Bound", "n = 24", "-9.0", "0.0", "10.36 s", "0.20 MB", "66.56 %", "473709"],
        ["Simulated Annealing", "n = 24", "-8.0 (-9)", "0.63", "0.43 s", "0.01 MB", "37.63 %", "0"],
        ["Genetic Algorithm", "n = 24", "-6.4 (-8)", "1.02", "0.53 s", "0.10 MB", "36.49 %", "0"],
        ["Hybrid GA-Beam-SA", "n = 24", "-8.0 (-8)", "0.0", "0.85 s", "0.21 MB", "38.33 %", "0"],
        ["Baseline", "n = 50", "-6.4 (-7)", "0.49", "0.18 s", "0.01 MB", "0.69 %", "0"],
        ["Beam Search", "n = 50", "-13.0", "0.0", "0.60 s", "0.36 MB", "39.76 %", "0"],
        ["Branch & Bound", "n = 50", "-13.0", "0.0", "13.00 s", "0.36 MB", "66.4 %", "473179"],
        ["Simulated Annealing", "n = 50", "-12.4 (-13)", "0.49", "0.70 s", "0.01 MB", "38.73 %", "0"],
        ["Genetic Algorithm", "n = 50", "-5.4 (-7)", "0.8", "0.79 s", "0.44 MB", "47.68 %", "0"],
        ["Hybrid GA-Beam-SA", "n = 50", "-13.0 (-13)", "0.0", "1.65 s", "0.40 MB", "40.24 %", "0"],
    ]

    tbl = doc.add_table(rows=len(data_rows) + 1, cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    # Header format
    hdr_cells = tbl.rows[0].cells
    for c_idx, title in enumerate(headers):
        hdr_cells[c_idx].text = title
        set_cell_background(hdr_cells[c_idx], "184C78")
        p = hdr_cells[c_idx].paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for r in p.runs:
            r.font.name = "Calibri"
            r.font.size = Pt(8.5)
            r.font.bold = True
            r.font.color.rgb = RGBColor(255, 255, 255)

    # Data formatting
    for r_idx, row in enumerate(data_rows):
        row_cells = tbl.rows[r_idx + 1].cells
        bg_col = "F2F4F4" if r_idx % 2 == 1 else "FFFFFF"
        for c_idx, val in enumerate(row):
            row_cells[c_idx].text = val
            set_cell_background(row_cells[c_idx], bg_col)
            set_cell_margins(row_cells[c_idx], top=50, bottom=50, left=70, right=70)
            p = row_cells[c_idx].paragraphs[0]
            if c_idx in [2, 3, 4, 5, 6, 7]:
                p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
            for r in p.runs:
                r.font.name = "Calibri"
                r.font.size = Pt(8.5)
                if "(Opt)" in val or "(Best)" in val or "(GAP 0)" in val:
                    r.font.bold = True
                    r.font.color.rgb = COLOR_HIGHLIGHT

    p_sp = doc.add_paragraph()
    p_sp.paragraph_format.space_before = Pt(6)

    # -------------------------------------------------------------
    # SECTION 6: PYETJE & PËRGJIGJE PËR MBROJTJE
    # -------------------------------------------------------------
    add_h1("6. PYETJE-PËRGJIGJE TË DREJTPËRDREJTA PËR MBROJTJE (Q&A)")

    qa_list = [
        ("Pse është ky problem NP-plotë (NP-complete)?",
         "Crescenzi et al. (1998) vërtetuan se palosja optimale në modelin HP në rrjetë 2D është NP-complete (Berger dhe Leighton, 1998, për 3D). Kjo do të thotë, nëse P ≠ NP, se nuk ekziston algoritëm në kohë polinomiale që garanton zgjidhjen optimale në çdo instancë."),

        ("Çfarë është vetia e paritetit (Bipartite Parity Property) dhe si ndihmon?",
         "Rrjeta katrore 2D është një graf bipartit ku çdo hap alternon shumën e koordinatave (x+y mod 2). Dy aminoacide mund të jenë fqinje në rrjetë VETËM nëse indekset e tyre kanë paritet të kundërt (diferenca |i - j| është numër TEK). Dy mbetje H me diferencë çift nuk mund të kenë kontakt kurrë. Kjo na lejon të llogarisim një kufi të sipërm matematikor të kontakteve dhe të krasitim degët e kota në Branch & Bound."),

        ("Pse përdorët lëvizje relative (F, L, R) në vend të lëvizjeve absolute (U, D, L, R)?",
         "Lëvizjet absolute kanë simetri rrotulluese 4-fishe (0°, 90°, 180°, 270°) që krijojnë 4 sekuenca identike për të njëjtën strukturë fizike. Lëvizjet relative e eliminojnë këtë simetri dhe pamundësojnë kthimin e menjëhershëm 180° mbrapa, duke ulur hapësirën e kërkimit nga 4^(n-1) në 3^(n-2). Rregulli \"kthesa e parë jo-F duhet të jetë L\" heq edhe simetrinë pasqyrore (faktor 2)."),

        ("Pse lëvizjet e pivot-it (Madras-Sokal) janë më të mira se mutacioni i thjeshtë?",
         "Nëse ndryshojmë një drejtim në mes të vargut, të gjitha nyjet pasuese zhvendosen dhe përplasen me pjesën e parë me probabilitet mbi 95%. Lëvizja e pivot-it zgjedh një nyje dhe rrotullon rigidisht të gjithë bishtin me 90° ose 180°. Kjo ruan lidhjet e brendshme dhe lejon kërcime të mëdha për të dalë nga minimumet lokale. Por brenda një palosjeje kompakte pivot-i përplaset pothuajse gjithmonë, prandaj shtuam edhe pull moves (Lesh et al. 2003), që kërkojnë vetëm dy qeliza të lira."),

        ("Si funksionon kriteri Metropolis-Hastings në Simulated Annealing?",
         "Nëse një lëvizje e re përmirëson energjinë (ΔE <= 0), ajo pranohet gjithmonë. Nëse e përkeqëson (ΔE > 0), ajo pranohet me probabilitet P = exp(-ΔE / T). Në temperatura të larta algoritmi pranon edhe lëvizje të këqija për të eksploruar territorin; në temperatura të ulëta sillet si kërkim zbritës (greedy)."),

        ("A e përmirëson hibridi rezultatin, siç pyet detyra?",
         "Po, pas ridizajnimit. Versioni i parë (GA → SA e shkurtër) ishte më keq se SA e thjeshtë, sepse faza SA ishte 8 herë më e shkurtër dhe pivot-i nuk e lëviz dot një palosje kompakte. Versioni i ri: GA → Beam Search → 3 kandidatët më të fortë → SA me pull moves, me të njëjtin buxhet SA. Rezultati: mesatarja më e mirë ndër heuristikat në të 5 gjatësitë, devijim standard 0, dhe optimumi -8 te n = 18 në çdo seed. Kostoja është rreth 2.4 herë koha e SA-së."),

        ("Sa krasit kufiri në Branch & Bound?",
         "Ndarja bëhet sipas arsyes. Te n = 24, B&B preu 473,709 degë me kufi, 126,624 për shkak të përplasjeve dhe 1,069 me beam-in e warm start-it. Te Beam Search, rreth 75% e prerjeve vijnë nga prerja e beam-it, e cila NUK është reduktim i sigurt. Versioni i parë i projektit e paraqiste gabimisht këtë si krasitje me kufi: kontrolli i kufirit nuk aktivizohej kurrë. Kjo u rregullua dhe tani ka test që e kontrollon."),

        ("Cili është ndryshimi mes Beam Search dhe Branch & Bound?",
         "Beam Search hedh degë pa provë (mban vetëm 40 më të mirat), prandaj mund ta humbasë optimumin: te n = 18 gjen -6. B&B pret vetëm kur kufiri i pranueshëm provon se dega nuk e kalon dot zgjidhjen më të mirë, prandaj kur mbaron brenda buxhetit rezultati është i provuar optimal: -8 te n = 18."),

        ("Pse B&B nuk e provon optimumin te n = 24?",
         "Për ta provuar -9 duhet të tregojë që asnjë degë nuk arrin -10. Kufiri i paritetit thotë -11, pra është 2 kontakte shumë optimist, kështu që shumë degë nuk priten dhe 300,000 nyje nuk mjaftojnë. Kjo është rritja eksponenciale O(3^(n-2)) në praktikë. Një kufi më i ngushtë do të krasiste më shumë."),

        ("Cili algoritëm arriti energjinë më të mirë dhe pse?",
         "B&B është i vetmi që e provon optimumin (n = 12, 18) dhe gjen -9 te n = 24. Ndër heuristikat, hibridi GA → Beam → SA ka mesataren më të mirë në të gjitha gjatësitë (n = 50: -13, i barabartë me Beam Search). SA me pull moves është metoda stokastike e vetme më e fortë (n = 50: mesatarisht -12.4)."),

        ("Pse përdorët 5 seed?",
         "SA, GA, Hybrid dhe Baseline janë të rastësishme. Me një seed mund të kesh fat: GA te n = 24 jep nga -5 deri në -8 (std 1.02), SA nga -7 deri në -9. Me 5 seed raportojmë mesataren, më të mirën dhe devijimin standard, kështu që krahasimi është i drejtë."),
        ("Cili është funksioni i energjisë dhe çfarë përfshin?",
         "E(S) = E_interaction + E_collision + E_structure = c · (numri i kontakteve H-H) + λ · (numri i mbivendosjeve) + w · R_g². "
         "E_interaction është tërheqja midis mbetjeve H fqinje që nuk janë të njëpasnjëshme në varg (c = -1). E_collision është penalizimi për dy mbetje në të njëjtën qelizë (λ = 1000): "
         "një palosje e tillë është e pavlefshme, dhe vetëm GA e përdor penalizimin si udhëzim, ndërsa të tjerët e refuzojnë menjëherë. E_structure shpërblen kompaktësinë (w · rrezja e rrotullimit në katror; w = 0 në eksperimente). "
         "Të tre parametrat jepen nga përdoruesi (--contact, --collision, --compactness)."),

        ("Si i jep programit një proteinë dhe çfarë kthen ai?",
         "python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY --time-limit 5. Input: sekuenca (ose --hp, ose --length për varg të rastësishëm), parametrat e energjisë, koha maksimale për algoritëm "
         "dhe kufizimi opsional --max-side K (palosja duhet të hyjë në katror K×K). Output: struktura (ASCII, koordinata, PNG), energjia e ndarë në tre terma, konfigurimet e eksploruara, "
         "ato të vlefshme dhe të pavlefshme, koha, memoria dhe tabela krahasuese. Për sekuencën e shembullit të profesorit, B&B gjen dhe PROVON optimumin -7."),

        ("Çfarë ndodh kur mbaron koha (--time-limit)?",
         "Çdo algoritëm kontrollon orën dhe kthen palosjen më të mirë të vlefshme që ka gjetur deri atëherë. Beam Search i përfundon nivelet e mbetura me gjerësi 1 (në mënyrë greedy), "
         "që të kthejë gjithmonë një palosje të plotë. B&B atëherë raporton proven_optimal = False, sepse nuk e ka mbaruar kërkimin."),
    ]

    for q, a in qa_list:
        add_p(f"P: {q}", bold_prefix=None)
        doc.paragraphs[-1].runs[0].font.bold = True
        doc.paragraphs[-1].runs[0].font.color.rgb = COLOR_PRIMARY
        add_p(f"Përgjigje: {a}")
        doc.paragraphs[-1].paragraph_format.space_after = Pt(6)

    # -------------------------------------------------------------
    # SECTION 7: DEMO COMMANDS CHEAT SHEET
    # -------------------------------------------------------------
    add_h1("7. KOMANDAT E DEMONSTRIMIT PRAKTIK (LIVE DEMO)")
    add_callout(
        "Komandat e shpejta që do të ekzekutosh në terminal para profesorit:",
        "1. python tasks.py check  --> Tregon progresin 100% (19/19 kërkesa të përmbushura)\n"
        "2. python tasks.py test   --> Ekzekuton 12 testet automatike (12 passed in 0.23s)\n"
        "3. python tasks.py run    --> Llogarit dhe shfaq tabelën krahasuese të të 5 algoritmeve në kohë reale\n"
        "4. python tasks.py plots  --> Gjeneron grafikët e shkallëzimit dhe konvergjencës në docs/figures/\n"
        "5. Hape imazhin: docs/diagrams/best_folded_structure.png  --> Tregon palosjen e bukur 2D me kontaktet H-H!"
    )

    out_path = Path("docs/Udhezues_Mbrojtje_DAA_Leonis_Morina.docx")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out_path)
    print(f"Saved: {out_path}")
    return out_path


if __name__ == "__main__":
    create_study_guide()

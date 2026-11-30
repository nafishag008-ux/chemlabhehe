import json
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Draw, Crippen, Lipinski, rdMolDescriptors

st.set_page_config(page_title="Cheminformatics Virtual Laboratory", page_icon="🧪", layout="wide")

# ---------- helper functions ----------
def get_mol(smiles):
    return Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None

def properties(mol):
    return {
        "Molecular Formula": rdMolDescriptors.CalcMolFormula(mol),
        "Molecular Weight": round(Descriptors.MolWt(mol), 2),
        "LogP": round(Crippen.MolLogP(mol), 2),
        "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "H-Bond Donors": Lipinski.NumHDonors(mol),
        "H-Bond Acceptors": Lipinski.NumHAcceptors(mol),
        "Rotatable Bonds": Lipinski.NumRotatableBonds(mol),
        "Rings": rdMolDescriptors.CalcNumRings(mol),
    }

def show_3d(mol, style):
    mh = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mh, randomSeed=42) != 0:
        st.warning("Could not generate 3D structure.")
        return
    block = json.dumps(Chem.MolToMolBlock(mh))
    html = f"""
    <div id="v" style="width:100%;height:400px;"></div>
    <script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.0.4/3Dmol-min.js"></script>
    <script>
      let v = $3Dmol.createViewer(document.getElementById('v'), {{backgroundColor:'black'}});
      v.addModel({block}, 'sdf');
      v.setStyle({{}}, {{{style}:{{}}}});
      v.zoomTo(); v.render();
    </script>"""
    components.html(html, height=410)

def smiles_box():
    smiles = st.text_input("Enter SMILES", st.session_state.get("smiles", "CC(=O)OC1=CC=CC=C1C(=O)O"))
    st.session_state["smiles"] = smiles
    return smiles, get_mol(smiles)

# ---------- sidebar ----------
st.sidebar.title("🧪 Virtual Lab")
page = st.sidebar.radio("Navigation", [
    "Home", "Theory", "Molecular Visualization", "Molecular Properties Report",
    "Structure–Property Analysis", "Assessment", "Final Project Report"])
st.sidebar.divider()
st.sidebar.subheader("Student Information")
name = st.sidebar.text_input("Student Name")
reg = st.sidebar.text_input("Registration Number")

# ---------- pages ----------
if page == "Home":
    st.markdown("<h1 style='text-align:center'>🧪 Cheminformatics Virtual Laboratory</h1>"
                "<h3 style='text-align:center;color:#1f77b4'>SRM Institute of Science and Technology, Tiruchirappalli</h3>"
                "<p style='text-align:center'><b>Faculty of Engineering and Technology | School of Sciences | Division of Chemistry</b></p><hr>",
                unsafe_allow_html=True)
    st.header("Welcome to the Virtual Laboratory")
    st.write("This interactive virtual laboratory helps students understand cheminformatics and computational chemistry.")
    st.subheader("What can students do?")
    for t in ["Enter any SMILES notation", "Validate molecular structures", "Generate 2D structures",
              "Generate interactive 3D structures", "Select different visualization styles",
              "Calculate molecular properties"]:
        st.markdown(f"✅ {t}")

elif page == "Theory":
    st.header("📖 Theory")
    st.subheader("SMILES")
    st.write("SMILES is a text notation for molecules. Examples: Ethanol = `CCO`, Benzene = `c1ccccc1`.")
    st.subheader("Descriptors")
    st.write("Molecular weight, LogP (lipophilicity), TPSA (polar surface area), H-bond donors/acceptors, rotatable bonds.")
    st.subheader("Lipinski's Rule of Five")
    st.write("MW ≤ 500, LogP ≤ 5, H-bond donors ≤ 5, H-bond acceptors ≤ 10.")

elif page == "Molecular Visualization":
    st.header("🧬 Molecular Visualization")
    smiles, mol = smiles_box()
    if mol is None:
        st.error("❌ Invalid SMILES")
    else:
        st.success("✅ Valid structure")
        c1, c2 = st.columns(2)
        c1.subheader("2D Structure")
        c1.image(Draw.MolToImage(mol, size=(400, 350)))
        c2.subheader("3D Structure")
        style = c2.selectbox("Style", ["stick", "sphere", "line"])
        with c2:
            show_3d(mol, style)

elif page == "Molecular Properties Report":
    st.header("📊 Molecular Properties Report")
    smiles, mol = smiles_box()
    if mol is None:
        st.error("❌ Invalid SMILES")
    else:
        p = properties(mol)
        c1, c2 = st.columns(2)
        c1.image(Draw.MolToImage(mol, size=(400, 350)))
        c2.dataframe(pd.DataFrame({"Property": p.keys(), "Value": [str(v) for v in p.values()]}),
                     hide_index=True)
        ok = p["Molecular Weight"] <= 500 and p["LogP"] <= 5 and p["H-Bond Donors"] <= 5 and p["H-Bond Acceptors"] <= 10
        st.success("Passes Lipinski's Rule of Five") if ok else st.warning("Violates Lipinski's Rule of Five")

elif page == "Structure–Property Analysis":
    st.header("📈 Structure–Property Analysis")
    text = st.text_area("Enter SMILES (one per line)", "CO\nCCO\nCCCO\nCCCCO\nCCCCCO")
    rows = []
    for s in text.splitlines():
        m = get_mol(s)
        if m:
            p = properties(m)
            rows.append({"SMILES": s.strip(), "MW": p["Molecular Weight"], "LogP": p["LogP"], "TPSA": p["TPSA"]})
    if rows:
        df = pd.DataFrame(rows)
        st.dataframe(df, hide_index=True)
        prop = st.selectbox("Plot property", ["MW", "LogP", "TPSA"])
        st.bar_chart(df.set_index("SMILES")[prop])

elif page == "Assessment":
    st.header("📝 Assessment")
    qs = [("What does SMILES stand for?", ["Simplified Molecular Input Line Entry System", "Simple Molecule List", "None"], 0),
          ("SMILES of ethanol?", ["CCO", "c1ccccc1", "CC(=O)O"], 0),
          ("Lipinski maximum molecular weight?", ["300", "500", "1000"], 1),
          ("LogP measures?", ["Acidity", "Lipophilicity", "Colour"], 1)]
    answers = [st.radio(f"Q{i+1}. {q}", o, index=None, key=i) for i, (q, o, _) in enumerate(qs)]
    if st.button("Submit"):
        st.session_state["score"] = sum(a == o[c] for a, (_, o, c) in zip(answers, qs))
    if "score" in st.session_state:
        st.success(f"Score: {st.session_state['score']} / {len(qs)}")

elif page == "Final Project Report":
    st.header("📄 Final Project Report")
    smiles = st.session_state.get("smiles", "CC(=O)OC1=CC=CC=C1C(=O)O")
    mol = get_mol(smiles)
    lines = [f"Student: {name}", f"Registration No.: {reg}", f"SMILES: {smiles}"]
    if mol:
        lines += [f"{k}: {v}" for k, v in properties(mol).items()]
    if "score" in st.session_state:
        lines.append(f"Assessment score: {st.session_state['score']}")
    st.text("\n".join(lines))
    st.download_button("⬇️ Download report", "\n".join(lines), file_name="report.txt")

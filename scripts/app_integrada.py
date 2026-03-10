import streamlit as st

# 1) Configuració de la pàgina: wide mode
st.set_page_config(layout="wide")

from subapps import app
from subapps import app_boxplot
from subapps import app_cosmos

def main():
    opcions = ["GEN Explorer", "GEN Boxplots", "COSMOS"]
    eleccio = st.sidebar.radio("Pàgines:", opcions, index=0)

    if eleccio == "GEN Explorer":
        app.main()
    elif eleccio == "GEN Boxplots":
        app_boxplot.main()
    else:
        app_cosmos.main()

if __name__ == "__main__":
    main()
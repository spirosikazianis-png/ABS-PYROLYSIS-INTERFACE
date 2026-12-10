import streamlit as st
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from scipy.stats import linregress
import os

# Set page configuration to wide
st.set_page_config(
    page_title="ABS Pyrolysis Reaction Analysis",
    page_icon="🧪",
    layout="wide"
)

st.title("🧪 ABS Pyrolysis Reaction Analysis Interface")
st.markdown("Αναζήτηση αντιδράσεων πυρόλυσης ABS, υπολογισμός κλίσεων ($Slope$) και απεικόνιση $LnK$ ως προς $1/T$.")

# 1. Load Data
EXCEL_FILE = 'claude interface.xlsx'

@st.cache_data
def load_data():
    if not os.path.exists(EXCEL_FILE):
        st.error(f"Το αρχείο '{EXCEL_FILE}' δεν βρέθηκε στον ίδιο φάκελο!")
        return None
    df = pd.read_excel(EXCEL_FILE)
    return df

df = load_data()

if df is not None:
    # Temperatures & 1/T values
    temperatures = [298.15, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000, 1050, 1100, 1150, 1200, 1250, 1300]
    inv_T = [1 / T for T in temperatures]

    lnk_cols = ['LnK 298,15', 'LnK 350', 'LnK 400', 'LnK 450', 'LnK 500', 'LnK 550', 
                'LnK 600', 'LnK 650', 'LnK 700', 'LnK 750', 'LnK 800', 'LnK 850', 
                'LnK 900', 'LnK 950', 'LnK 1000', 'LnK 1050', 'LnK 1100', 'LnK 1150', 
                'LnK 1200', 'LnK 1250', 'LnK 1300']

    # Pre-compute global min/max for fixed axis ranges
    all_lnk_vals = df[lnk_cols].values.flatten().astype(float)
    global_lnk_min = float(np.nanmin(all_lnk_vals))
    global_lnk_max = float(np.nanmax(all_lnk_vals))
    
    # Add 5% padding to y-axis limits
    y_padding = (global_lnk_max - global_lnk_min) * 0.05
    fixed_y_range = [global_lnk_min - y_padding, global_lnk_max + y_padding]

    inv_t_min = min(inv_T)
    inv_t_max = max(inv_T)
    x_padding = (inv_t_max - inv_t_min) * 0.05
    fixed_x_range = [inv_t_min - x_padding, inv_t_max + x_padding]

    # Pre-compute slope (k) for each row via linear regression (LnK vs 1/T)
    slopes = []
    for idx, row in df.iterrows():
        y = row[lnk_cols].values.astype(float)
        res = linregress(inv_T, y)
        slopes.append(res.slope)

    df['Slope'] = slopes

    # Unique reactants and products
    reactants = ['Όλα'] + sorted(df['Reactant isomer'].dropna().unique().tolist())

    all_products = sorted(list(set(
        df['Product 1 isomer'].dropna().tolist() +
        df['Product 2 isomer'].dropna().tolist() +
        df['Product 3 isomer'].dropna().tolist()
    )))

    # 2. Sidebar Controls
    st.sidebar.header("🔍 Φίλτρα Αναζήτησης")

    selected_reactant = st.sidebar.selectbox("Επιλογή Αντιδρώντος:", reactants)

    selected_products = st.sidebar.multiselect(
        "Επιλογή Προϊόντων (1 ή περισσότερα):",
        options=all_products,
        default=[]
    )

    st.sidebar.markdown("---")
    fixed_axes = st.sidebar.checkbox("Σταθερή Βαθμονόμηση Αξόνων", value=True, help="Διατηρεί σταθερά τα όρια των αξόνων κατά την αλλαγή φίλτρων.")

    # 3. Filtering Logic
    filtered_df = df.copy()

    if selected_reactant != 'Όλα':
        filtered_df = filtered_df[filtered_df['Reactant isomer'] == selected_reactant]

    for prod in selected_products:
        cond = (
            (filtered_df['Product 1 isomer'] == prod) |
            (filtered_df['Product 2 isomer'] == prod) |
            (filtered_df['Product 3 isomer'] == prod)
        )
        filtered_df = filtered_df[cond]

    # 4. Main View
    st.markdown(f"### 📊 Βρέθηκαν **{len(filtered_df)}** αντιδράσεις")

    if not filtered_df.empty:
        # A. Large Plot taking full screen width at the top
        st.subheader("📈 Διάγραμμα LnK vs 1/T")
        
        fig = go.Figure()
        
        for idx, row in filtered_df.iterrows():
            lnk_vals = row[lnk_cols].values
            rxn_id = row['#']
            rxn_eq = row['Reaction equation']
            slope_val = row['Slope']
            
            fig.add_trace(go.Scatter(
                x=inv_T,
                y=lnk_vals,
                mode='lines+markers',
                marker=dict(size=7),
                line=dict(width=2),
                name=f"Rxn #{rxn_id} (Slope: {slope_val:,.1f})",
                hovertemplate=(
                    f"<b>Αντίδραση #{rxn_id}</b><br>"
                    f"1/T: %{{x:.6f}} K⁻¹<br>"
                    f"LnK: %{{y:.2f}}<br>"
                    f"<b>Slope (Κλίση):</b> {slope_val:,.2f}<br>"
                    f"<i>{rxn_eq}</i><extra></extra>"
                )
            ))
            
        xaxis_opts = dict(
            title=dict(
                text="<b>1/T (K⁻¹)</b>",
                font=dict(size=16)
            ),
            tickfont=dict(size=14),
            gridcolor='lightgray',
            showgrid=True
        )
        
        yaxis_opts = dict(
            title=dict(
                text="<b>LnK</b>",
                font=dict(size=16)
            ),
            tickfont=dict(size=14),
            gridcolor='lightgray',
            showgrid=True
        )

        if fixed_axes:
            xaxis_opts['range'] = fixed_x_range
            yaxis_opts['range'] = fixed_y_range

        fig.update_layout(
            xaxis=xaxis_opts,
            yaxis=yaxis_opts,
            hovermode="closest",
            template="plotly_white",
            height=750,
            margin=dict(l=50, r=50, t=30, b=120),
            legend=dict(
                font=dict(size=13),
                orientation="h",
                yanchor="top",
                y=-0.20,
                xanchor="center",
                x=0.5
            )
        )
        
        st.plotly_chart(fig, use_container_width=True)

        st.markdown("---")

        # B. Table placed below the chart with Slope column at the end
        st.subheader("📋 Πίνακας Αντιδράσεων & Κλίσεων (Slopes)")
        
        # Display dataframe with only '#', 'Reaction equation', and 'Slope'
        display_df = filtered_df[['#', 'Reaction equation', 'Slope']].copy()
        display_df['Slope'] = display_df['Slope'].apply(lambda x: f"{x:,.2f}")
        
        st.dataframe(
            display_df,
            use_container_width=True,
            height=400,
            column_config={
                "#": st.column_config.NumberColumn("Α/Α (#)", format="%d"),
                "Reaction equation": "Εξίσωση Αντίδρασης",
                "Slope": st.column_config.TextColumn("Slope (Κλίση ευθείας)")
            }
        )

    else:
        st.warning("Δεν βρέθηκαν αντιδράσεις που να ικανοποιούν όλα τα επιλεγμένα κριτήρια.")

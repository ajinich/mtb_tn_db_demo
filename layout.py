import os
from static_vars_functions import *

import dash
import dash_bootstrap_components as dbc
# import dash_core_components as dcc
# import dash_html_components as html
# import dash_table as dt
import dash_daq as daq
from dash import dcc, html
from dash import dash_table as dt
import numpy as np
import pandas as pd
import plotly.graph_objs as go
from dash.dependencies import Input, Output
from dash.exceptions import PreventUpdate
from numpy import inf


#####
# Shared building blocks
#####

FOREST = '#1a6b52'

# style shared by all data tables
table_header_style = {'color': FOREST, 'font-weight': 'bold', 'textAlign': 'center',
                      'backgroundColor': '#f4f7f5', 'border': 'none'}
table_cell_font = '"Plus Jakarta Sans", system-ui, sans-serif'
table_odd_row = {'if': {'row_index': 'odd'}, 'backgroundColor': '#f8faf9'}


def info(tip_id, text):
    """Small ⓘ badge with a plain-language tooltip."""
    return html.Span([
        html.Span('i', id=tip_id, className='info'),
        dbc.Tooltip(text, target=tip_id, placement='right'),
    ])


def field(label, control, tip_id=None, tip=None, hint=None):
    """A labelled control, optionally with a tooltip and a hint underneath."""
    label_children = [label] + ([info(tip_id, tip)] if tip_id else [])
    children = [html.Label(label_children, className='field-label'), control]
    if hint:
        children.append(html.Div(hint, className='hint'))
    return html.Div(children, className='field')


def howto(*children):
    """'How to read this' note shown under a chart or table."""
    return html.Div([html.B('How to read this: ')] + list(children), className='howto')


def page_header(title, intro):
    return html.Div([html.H1(title, className='page-title'),
                     html.P(intro, className='page-intro')])


def panel(children, title=None, step=None, className=''):
    head = []
    if title:
        head = [html.Div(([html.Span(step, className='step')] if step else []) + [title],
                         className='panel-title')]
    return html.Div(head + children, className=f'panel {className}'.strip())


def rods(specs):
    """Decorative rod-shaped bacteria; specs are (top, right, width, angle)."""
    return [html.Span(className='rod', style={'top': t, 'right': r, 'width': w,
                                               'height': f'calc({w} / 3)',
                                               'transform': f'rotate({a}deg)'})
            for t, r, w, a in specs]


#####
# Home page
#####

home = html.Div([
    html.Div(rods([('20px', '-30px', '220px', -20), ('150px', '120px', '140px', 25),
                   ('40px', '300px', '90px', 10), ('230px', '-20px', '120px', -35)]) + [
        html.H1(['Which ', html.I('M. tuberculosis'), ' genes matter, and when?']),
        html.P('MtbTnDB gathers transposon screens from published studies into one place. '
               'Find out which genes the TB bacterium needs to survive in different conditions — '
               'no need to read the papers first.', className='lead'),
        html.Div([
            html.Div([html.B(f'{len(metadata)}'), html.Span('experiments')], className='stat'),
            html.Div([html.B(f'{metadata.paper_title.nunique()}'), html.Span('studies')], className='stat'),
            html.Div([html.B(f'{len(gene_metadata_df):,}'), html.Span('genes')], className='stat'),
            html.Div([html.B(f'{len(df_interact):,}'), html.Span('gene partnerships')], className='stat'),
        ], className='stats'),
    ], className='hero'),

    dbc.Row([
        dbc.Col(dcc.Link([
            html.Div('🧪', className='icon'),
            html.H3('Explore an experiment'),
            html.P('Pick a condition — a drug, a nutrient, an infection model — and see which genes '
                   'the bacterium needed to survive it.'),
            html.Span('Open experiments →', className='go'),
        ], href='/analyze_datasets', className='start-card'), md=4, className='mb-3'),
        dbc.Col(dcc.Link([
            html.Div('🔎', className='icon'),
            html.H3('Look up a gene'),
            html.P('Type a gene name like dnaA or an ID like Rv0001 and see how it behaved '
                   'in every experiment in the database.'),
            html.Span('Open genes →', className='go'),
        ], href='/analyze_genes', className='start-card'), md=4, className='mb-3'),
        dbc.Col(dcc.Link([
            html.Div('🔗', className='icon'),
            html.H3('Co-essentiality'),
            html.P('Genes that rise and fall together across experiments often work together. '
                   'Use this to guess what an unknown gene does.'),
            html.Span('Open co-essentiality →', className='go'),
        ], href='/co-essentiality', className='start-card'), md=4, className='mb-3'),
    ]),

    html.Div([
        html.H2('New to TnSeq? Here is the idea in three steps', className='panel-title',
                style={'fontSize': '1.15rem'}),
        dbc.Row([
            dbc.Col([html.Div('1', className='num'),
                     html.P([html.B('Break one gene per bacterium. '),
                             'A "transposon" — a jumping piece of DNA — lands in a random gene in each '
                             'of millions of bacteria, switching that gene off.'])], md=4),
            dbc.Col([html.Div('2', className='num'),
                     html.P([html.B('Grow them in a condition. '),
                             'The whole mixed population is grown somewhere: in a drug, on a nutrient, '
                             'or inside a mouse.'])], md=4),
            dbc.Col([html.Div('3', className='num'),
                     html.P([html.B('Count who survived. '),
                             'If bacteria missing gene X disappeared, gene X was needed there. '
                             'That is what every chart on this site is built from.'])], md=4),
        ]),
        html.Div(['Unsure about a term? The ', dcc.Link('Help page', href='/README'),
                  ' has a short glossary.'], className='hint'),
    ], className='panel newhere'),
], className='page')


#####
# Experiments page (analyze datasets)
#####

analyze_datasets = html.Div([
    page_header('Explore an experiment',
                'Choose an experiment on the left, then decide how strong a result must be to count as a hit. '
                'The results on the right update as you go.'),
    dbc.Row([
        # ---- settings ----
        dbc.Col(html.Div([
            panel([
                field('Narrow the list by',
                      dcc.Dropdown(id="sel_filter", options=[{"label": x, "value": x} for x in unique_filter_col],
                                   value=unique_filter_col[0]),
                      'tip_filter', 'Optional. Pick a property (e.g. carbon source) to shorten the experiment list.'),
                field('Condition',
                      dcc.Dropdown(id="filter_conditions", clearable=False, value="All"),
                      'tip_condition', 'The value of that property, e.g. "cholesterol". Leave as "All" to see everything.'),
                field('Experiment',
                      dcc.Dropdown(id='sel_dataset', value=unique_expts[0], clearable=False),
                      'tip_dataset', 'Each experiment compares bacteria grown in one condition against a control.'),
                field('Data version',
                      dcc.Dropdown(id='sel_standardized', clearable=False),
                      'tip_version', 'Standardized: re-analysed with one shared method so experiments are comparable. '
                                     'Original: the numbers exactly as the paper published them.'),
                html.A('⬇ Download this experiment (CSV)', id='download_dataset', download="", href="",
                       target="_blank", className='btn-download'),
            ], title='Your experiment', step='1'),
            panel([
                field('Effect size (log2FC)',
                      html.Div(daq.Slider(id='log2FC', min=0, max=6, value=1, step=0.5,
                                          size=260,
                                          marks={x: x for x in range(0, 7)}, color=FOREST,
                                          handleLabel={"showCurrentValue": True, "label": "log2FC"}),
                               className='slider-wrap'),
                      'tip_log2fc', 'How much a mutant grew or shrank. 1 = doubled or halved, 2 = four-fold. '
                                    'Higher means only big effects count.'),
                field('Confidence (q-value)',
                      html.Div(daq.Slider(id='q-val', min=0, max=1, value=0.05, step=0.05,
                                          marks={x / 10: x / 10 for x in range(1, 11)},
                                          size=260, color=FOREST,
                                          handleLabel={"showCurrentValue": True, "label": "q-val"}),
                               className='slider-wrap'),
                      'tip_qval', 'The chance a result is a fluke, after accounting for testing thousands of genes. '
                                  'Lower is stricter; 0.05 is the usual choice.'),
            ], title='What counts as a hit', step='2'),
        ], className='sidebar'), lg=4, xl=3),

        # ---- results ----
        dbc.Col(panel([
            html.Div(id='num_significant', className='hit-summary'),
            dbc.Tabs([
                dbc.Tab(label='Volcano & genes', tab_id='tab_volcano', children=[
                    dbc.Row([
                        dbc.Col([dcc.Loading(id='loading_volcano',
                                             children=dcc.Graph(id='volcano'))], xl=7),
                        dbc.Col([dcc.Loading(id='loading_dataset_table',
                                             children=dt.DataTable(id='sel_dataset_table',
                                                                   columns=[{"name": i, "id": i} for i in [
                                                                       'Rv_ID', 'gene_name', 'log2FC',
                                                                       'q-val']],
                                                                   sort_action='native',
                                                                   row_selectable='multi',
                                                                   selected_rows=[],
                                                                   page_action='native',
                                                                   page_size=15,
                                                                   page_current=0,
                                                                   style_header=table_header_style,
                                                                   style_cell_conditional=[
                                                                       {'if': {'column_id': 'q-val'},
                                                                        'width': '30%'}
                                                                   ],
                                                                   style_data_conditional=[table_odd_row],
                                                                   style_cell={
                                                                       'font-family': table_cell_font,
                                                                       'font-size': 14,
                                                                       'height': '10px',
                                                                       'textOverFlow': 'ellipsis',
                                                                       'text-align': 'center',
                                                                       'overflow': 'hidden',
                                                                       'border': 'none',
                                                                       'borderBottom': '1px solid #edf2ef'
                                                                   },
                                                                   ))], xl=5),
                    ]),
                    howto('each dot is a gene. Further ', html.B('left'), ' = the mutant grew worse, so the gene was ',
                          'needed in this condition; further ', html.B('right'), ' = it grew better without the gene. ',
                          html.B('Higher'), ' = more confident. Tick genes in the table to highlight them on the plot.'),
                ]),
                dbc.Tab(label='Gene categories', tab_id='tab_cog', children=[
                    field('Show categories that are',
                          dcc.Dropdown(id='sel_cog',
                                       options=[{'label': x, 'value': x} for x in
                                                ['Under-represented', 'Over-represented']],
                                       value='Under-represented'),
                          'tip_cog', 'Under-represented: look at genes whose mutants were depleted (the "needed" genes). '
                                     'Over-represented: look at genes whose mutants were enriched.'),
                    dcc.Loading(id='loading_cog', children=dcc.Graph(id='cog')),
                    howto('genes are grouped by job (COG categories: energy, cell wall, DNA repair…). '
                          'Each bar compares how common that job is among the selected genes with how common it is '
                          'in the whole genome. Bars past the dotted line at 1 = that kind of gene turns up more '
                          'often than chance would predict.'),
                ]),
                dbc.Tab(label='Unstudied essentials', tab_id='tab_bubble', children=[
                    dcc.Loading(id='loading_bubble', children=dcc.Graph(id='bubble_plot')),
                    howto('genes the bacterium needs here, sorted by how well understood they already are. '
                          'Needed-but-poorly-studied genes are promising targets for follow-up work.'),
                ]),
                dbc.Tab(label='About this experiment', tab_id='tab_about', children=[
                    html.Div(id='dataset_metadata', className='about-block'),
                ]),
            ], active_tab='tab_volcano'),
        ]), lg=8, xl=9),
    ]),
], className='page')


#####
# Genes page (analyze genes)
#####

analyze_genes = html.Div([
    page_header('Look up a gene',
                'Pick a gene to see its results in every experiment in the database, side by side.'),
    dbc.Row([
        dbc.Col(html.Div([
            panel([
                field('Gene',
                      dcc.Dropdown(id='sel_gene',
                                   options=[{'label': x, 'value': x}
                                            for x in unique_Rvs_genes],
                                   placeholder='Type a name or ID, e.g. dnaA or Rv0001',
                                   multi=False,
                                   searchable=True),
                      'tip_gene', 'Search by gene name (dnaA) or Rv number (Rv0001).'),
                field('Data version',
                      dcc.Dropdown(id='sel_standardized_gene_table',
                                   options=[
                                       {'label': x, 'value': x} for x in ['Standardized', 'Original']],
                                   value='Standardized', clearable=False,
                                   multi=False),
                      'tip_gene_version', 'Standardized: re-analysed with one shared method so experiments are comparable. '
                                          'Original: the numbers exactly as each paper published them.'),
            ], title='Choose a gene', step='1'),
            panel([html.Div(id='gene_metadata', className='about-block',
                            children=html.Span('Pick a gene to see what it does.', className='empty-hint'))],
                  title='About this gene'),
        ], className='sidebar'), lg=4, xl=3),

        dbc.Col(panel([
            dt.DataTable(id='sel_gene_table',
                         columns=sel_gene_table_columns,
                         sort_action='native',
                         page_action='native',
                         page_size=15,
                         page_current=0,
                         style_table={
                             'width': '100%',
                             'margin-left': '0px',
                             'overflowX': 'auto',
                         },
                         style_cell={
                             'font-family': table_cell_font,
                             'font-size': 12,
                             'whiteSpace': 'normal',
                             'height': 'auto',
                             'maxWidth': '120px',
                             'textAlign': 'center',
                             'border': 'none',
                             'borderBottom': '1px solid #edf2ef'
                         },
                         style_header=table_header_style,
                         style_data_conditional=[
                             table_odd_row,
                             {'if': {'column_id': 'Expt'}, 'maxWidth': '300px'},
                             {'if': {'column_id': 'meaning'}, 'width': '250px'},
                             {'if': {'column_id': 'log2FC'}, 'width': '60px'},
                             {'if': {'column_id': 'q-val'}, 'width': '60px'},
                             {'if': {'column_id': 'gene_name'}, 'width': '100px'},
                             {'if': {'column_id': 'num replicates control'}, 'width': '50px'},
                             {'if': {'column_id': 'num replicates experimental'},
                              'width': '50px'},
                             {'if': {'column_id': 'Expt'}, 'whiteSpace': 'pre-line'},
                             {'if': {'column_id': 'paper'}, 'width': '300px'},
                         ],
                         ),
            howto('one row per experiment. A strongly ', html.B('negative log2FC'), ' with a ', html.B('low q-value'),
                  ' means the gene was needed in that condition. Click a column header to sort — '
                  'try sorting by log2FC to see where the gene mattered most. "Track View" opens the raw insertion data.'),
        ], title='This gene across every experiment'), lg=8, xl=9),
    ]),
], className='page')


#####
# Co-essentiality page
#####

co_essentiality = html.Div([
    page_header('Co-essentiality',
                'Genes whose results rise and fall together across many experiments often work together. '
                "Pick a gene to see its statistically significant partners."),
    # settings sit above the results here so the comparison grid gets the full page width
    dbc.Row([
        dbc.Col(panel([
            dbc.Row([
                dbc.Col(field('Gene',
                              dcc.Dropdown(id='sel_gene',
                                           options=[{'label': x, 'value': x}
                                                    for x in co_genes],
                                           placeholder='Type a name or ID, e.g. dnaA or Rv0001',
                                           multi=False,
                                           searchable=True, value=co_genes[0]),
                              'tip_co_gene', 'Only genes with at least one significant partner are listed.'), sm=6),
                dbc.Col(field('Data shown',
                              dcc.Dropdown(id='sel_warped_gene',
                                           options=[
                                               {'label': x, 'value': x} for x in ['Raw Data', 'Warped']],
                                           value='Warped', clearable=False,
                                           multi=False),
                              'tip_warped', 'Warped: adjusted so near-duplicate experiments do not count twice '
                                            '(Generalized Least Squares; Jinich et al. 2022). This is what significance is based on. '
                                            'Raw Data: the unadjusted log2FC values.'), sm=6),
            ]),
        ], title='Choose a gene', step='1'), lg=6),
        dbc.Col(panel([html.Div(id='gene_metadata', className='about-block')], title='About this gene'), lg=6),
    ]),
    dbc.Row([
        dbc.Col(panel([
            dbc.Tabs([
                dbc.Tab(label='Comparison grid', tab_id='tab_grid', children=[
                    howto('each small plot compares two genes; each dot is one experiment. Dots along a line = '
                          'the genes behave alike. ', html.B('Solid'), ' plots with a p-value are a significant '
                          'co-essential pair (FDR < 0.001). ', html.B('Faded'), ' = not a significant pair, including a '
                          'gene against itself. When a gene has more than 10 neighbours, 10 are shown at random.'),
                    dcc.Loading(id='loading_correlation',
                                children=dcc.Graph(id='correlation_plot')),
                ]),
                dbc.Tab(label='Partner list', tab_id='tab_partners', children=[
                    dt.DataTable(id='sel_coesen_table',
                                 columns=sel_coesen_table_columns,
                                 sort_action='native',
                                 page_action='native',
                                 page_size=15,
                                 page_current=0,
                                 style_cell={
                                     'font-family': table_cell_font,
                                     'font-size': 14,
                                     'whiteSpace': 'normal',
                                     'height': 'auto',
                                     'maxWidth': '120px',
                                     'textAlign': 'center',
                                     'border': 'none',
                                     'borderBottom': '1px solid #edf2ef'
                                 },
                                 style_header=table_header_style,
                                 style_data_conditional=[table_odd_row],
                                 ),
                    howto('every significant pair involving this gene or its direct partners. Sort by ',
                          html.B('P-Value FDR'), ' to see the strongest links first. ',
                          html.B('Outlier Driven Flag = True'), ' means the link may rest on one or two unusual '
                          'experiments, so treat it with care.'),
                ]),
            ], active_tab='tab_grid'),
        ]), width=12),
    ]),
], className='page')


#####
# Help page (README)
#####

README = html.Div([
    page_header('Help & about',
                'What MtbTnDB is, how each page works, and what the terms mean.'),
    dbc.Row([
        dbc.Col([
            panel([
                html.P(['MtbTnDB (',
                        html.A("www.mtbtndb.app", href="https://www.mtbtndb.app", target="_blank"),
                        ") is an online database designed to facilitate the querying and analysis of standardized Mycobacterium tuberculosis (Mtb) Transposon Sequencing (TnSeq) datasets. The platform enables researchers to explore genetic fitness and coessentiality relationships using three primary modes of interaction:"]),
                html.P("Click on each section heading to expand and learn more details about the specific functionality.",
                       className='hint'),
                html.Ul([
                    html.Li([
                        html.B("Analyze Datasets:", id="adatasets", className='help-toggle'),
                        " View and explore TnSeq experimental screens.",
                        html.Br(),
                        html.Div([
                            html.P(["The ", html.B("Analyze Datasets"), " tab provides an interactive and information-rich overview of selected TnSeq experimental screens. Each dataset represents a pairwise comparison between an experimental condition and a control."]),
                            html.B("Features & Functionality"),
                            html.Ul([
                                html.Li([
                                    html.B("About this dataset"), ": A summary of the screen including:",
                                    html.Ul([
                                        html.Li("Description of the experimental condition."),
                                        html.Li("Number of control and experimental replicates."),
                                        html.Li("Links to the original publication.")
                                    ])]),
                                html.Li([
                                    html.B("Volcano Plot & Mutant Interrogation:"),
                                    html.Ul([
                                        html.Li("Displays differentially represented mutants."),
                                        html.Li("Adjustable log2 Fold Change (log2FC) and q-value cutoffs using interactive sliders."),
                                        html.Li("Selection of specific genes to highlight in the plot.")
                                    ])]),
                                html.Li([
                                    html.B("Additional Visualizations"),
                                    html.Ul([
                                        html.Li([html.B("COG Functional Category Bar Plot"), ": Highlights enriched Clusters of Orthologous Groups (COG) categories."]),
                                        html.Li([html.B("Conditional Essentiality vs. Annotation Status Bubble Plot"), ": Identifies genes that are conditionally essential but poorly annotated, guiding follow-up studies."])
                                    ])]),
                                html.Li([
                                    html.B("Filter By:"),
                                    html.Ul([
                                        html.Li("Select a specific condition to filter the dataset, e.g., by in vitro media."),
                                        html.Li("Choose the specific condition you wish to view studies for, e.g., 7H10."),
                                        html.Li("Select the  relevant dataset")
                                    ])
                                ]),
                            ]),
                            html.B("Example Use Case"),
                            html.Br(),
                            html.Br(),
                            "A researcher studying Mtb under a stress condition can use the Analyze Datasets tab to:",
                            html.Br(),
                            html.Ul([
                                html.Li("Select the relevant TnSeq dataset."),
                                html.Li("Examine gene fitness under experimental conditions."),
                                html.Li("Identify genes with significantly altered fitness using volcano and functional category plots.")
                            ]),
                            html.Br()
                        ], id="adatasets-c", style={"display": "none"})

                    ]),
                    html.Li([
                        html.B("Analyze Genes:", id="header-2", className='help-toggle'),
                        " Retrieve gene-specific experimental data.",
                        html.Br(),
                        html.Div([
                            html.P(["The ", html.B("Analyze Genes"), " tab allows users to query a specific gene and view its fitness profile across multiple TnSeq screens."]),
                            html.B("Features & Functionality"),
                            html.Ul([
                                html.Li([html.B("Gene Information")]),
                                html.Ul([
                                    html.Li("Known/probable function."),
                                    html.Li("Functional category classification (e.g., Tuberculist annotations)."),
                                    html.Li("Essentiality status (Essential/Nonessential, based on mBio criteria).")
                                ]),
                                html.Li([html.B("Experimental Fitness Data")]),
                                html.Ul([
                                    html.Li("Log2FC values and q-values for each dataset."),
                                    html.Li("Condition-specific fitness profiles."),
                                    html.Li([html.B("Track Views"), ": Graphical representation of transposon insertion sites within the gene."])
                                ])
                            ]),
                            html.B("Example Use Case"),
                            html.Br(),
                            "A researcher interested in the role of a specific gene under various conditions can:",
                            html.Br(),
                            html.Ul([
                                html.Li("Search for the gene by name or ID."),
                                html.Li("Review fitness data across multiple screens."),
                                html.Li("Examine essentiality calls and insertion track views to infer potential functional significance.")
                            ]),
                            html.Br()
                        ], id="content-2", style={"display": "none"})
                    ]),
                    html.Li([
                        html.B("Coessentiality Analysis:", id="header-3", className='help-toggle'),
                        " Identify and visualize correlated gene relationships.",
                        html.Br(),
                        html.Div([
                            html.P(["The ", html.B("Coessentiality"), " tab enables users to explore functional relationships between genes by analyzing statistical correlations in TnSeq fitness profiles across multiple experimental conditions."]),
                            html.B("Features & Functionality"),
                            html.Ul([
                                html.Li([html.B("Gene-Gene Correlation Data"), ":"]),
                                html.Ul([
                                    html.Li("List of significantly correlated genes with p-values."),
                                    html.Li("Known/probable function and functional category of the queried gene.")
                                ]),
                                html.Li(html.B("Interactive Visualization:")),
                                html.Ul([
                                    html.Li("Graphical representation of coessential gene networks."),
                                    html.Li("Displays both first-degree and second-degree relationships, allowing exploration of broader genetic interactions.")
                                ]),
                            ]),
                            html.B("Example Use Case"),
                            html.Br(),
                            "A researcher hypothesizing that a gene interacts with another can:",
                            html.Br(),
                            html.Ul([
                                html.Li("Input the gene name or ID."),
                                html.Li("Review correlated genes and their statistical significance."),
                                html.Li("Visualize the gene network to infer functional dependencies.")]),
                            html.Br()
                        ], id="content-3", style={"display": "none"})

                    ]),
                    # html.Li([
                    #    html.B("Data Accessibility & Download Options", id="header-4", style={"cursor": "pointer", "color": "blue"}),
                    #    html.Div(["Users can download individual TnSeq screens from the ", html.B("Analyze Datasets"), " tab. The ", html.B("About"), " tab provides details on data sources and updates."], id="content-4", style={"display": "none"})
                    #    ])
                ]),
                html.P('The modular design of MtbTnDB supports the addition of future datasets, including conditional essentiality screens using CRISPRi.'),
            ], title='About MtbTnDB'),
            panel([
                html.P("MtbTnDB provides a powerful and intuitive interface for exploring Mtb TnSeq data. By integrating interactive visualizations, standardized fitness data, and coessentiality analysis, the platform enables researchers to uncover gene functions, essentiality patterns, and functional relationships in Mtb. Future updates will expand dataset coverage, incorporating new methodologies such as CRISPRi-based screens."),
            ], title='Conclusion'),
        ], lg=7),
        dbc.Col([
            panel([
                html.Dl([
                    html.Dt('TnSeq (transposon sequencing)'),
                    html.Dd('A way to switch off one random gene in each of millions of bacteria, grow them together, '
                            'and count which mutants survive.'),
                    html.Dt('log2FC (log2 fold change)'),
                    html.Dd('How much a mutant grew or shrank compared with the control. 0 = no change, '
                            '−1 = halved, −2 = quartered, +1 = doubled. Negative means the gene was needed.'),
                    html.Dt('q-value'),
                    html.Dd('The chance a result is a fluke, corrected for testing thousands of genes at once. '
                            'q < 0.05 means about 5% of hits at that level may be false alarms.'),
                    html.Dt('Standardized vs Original'),
                    html.Dd('Standardized data was re-analysed with one shared method so experiments can be compared. '
                            'Original is exactly what each paper published.'),
                    html.Dt('Rv number'),
                    html.Dd('Each gene’s official ID in the reference strain H37Rv, e.g. Rv0001.'),
                    html.Dt('COG category'),
                    html.Dd('A label for a gene’s general job, such as energy production or cell wall building.'),
                    html.Dt('Co-essential'),
                    html.Dd('Two genes whose results go up and down together across many experiments. '
                            'They often work in the same pathway or protein complex.'),
                    html.Dt('Warped data'),
                    html.Dd('Results adjusted so near-duplicate experiments do not count twice when comparing genes.'),
                ], className='glossary'),
            ], title='Glossary'),
            panel([
                html.Ul([
                    html.Li(html.A("GitHub Repository", href="https://github.com/ajinich/mtb_tn_db_demo", target="_blank")),
                    html.Li(html.A("Raw Data", href="https://zenodo.org/records/15284946", target="_blank")),
                ]),
                html.P([
                    "For bug reports and data submissions, contact ",
                    html.A("Adrian Jinich", href="mailto:ajinich@health.ucsd.edu")
                ]),
            ], title='Code, data & contact'),
        ], lg=5),
    ]),
], className='page')

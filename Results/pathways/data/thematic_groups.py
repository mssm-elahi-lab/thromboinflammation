"""
Refined granular thematic grouping (Gen AI - ChatGPT with prompt: "Using the example mappings below, i want you to rigourously go through and extend the mappings of the pathways listed below exhaustively."

Example Mapping:
thematic_groups_granular = {
    "Angiogenesis & Neovascularization": [
        'Neovascularization Processes Wp4331',
        "Neovascularization Processes", "Sprouting Angiogenesis", 
        "Vascular Endothelial Growth Factor Receptor Activity", 
        "Pathological Neovascularization", 
        "Vascular Endothelial Growth Factor Signaling Pathway", 
        "Regulation Of Vascular Endothelial Growth Factor Production",  
        'Regulation Of Blood Vessel Remodeling', 
        'Abnormal Angiogenesis',
        'Abnormal Vascular Development',
        'Pathological Neovascularization'
    ],
    "Vascular Compartment": [
        'Vasculature'
    ],
    "Blood Vessel Tumors & Abnormalities": ['Arterial Tortuosity',
                                            'Abnormal Perineural Vascular Plexus Morphology', 
                                            "Capillary Hemangiomas", 
                                            "Facial Hemangioma", 
                                            'Abnormal Vascular Permeability'],
    "Cardiac Dysfunction & Disease": [
        "Positive Regulation Of Heart Contraction", 
        "Mitral Valve Prolapse", 'Hemopericardium', 
        'Thick Pulmonary Valve Cusps'
    ],
    "Cardiac Morphogenesis": [
        "Heart Morphogenesis", "Heart Development", "Atrial Septum Morphogenesis", 
        "Cardiac Atrium Morphogenesis", "Cardiocyte Differentiation", "Pulmonary Valve Morphogenesis",
        'Thick Mitral Valve',
        'Pericardial Edema',
         'Abnormal Myocardium Layer Morphology',
         'Perimembraneous Ventricular Septal Defect',
    ],
    "Neuronal Morphogenesis": [
        "Neuron Differentiation", "Generation Of Neurons", "Axon"
    ],
    "Synaptic Function": [
        "Synaptic Vesicle Endocytosis", "Regulation Of Synaptic Vesicle Endocytosis", 
        "Presynaptic Modulation Of Chemical Synaptic Transmission", "Postsynaptic Density"
    ],
    'Epithelial To Mesenchymal Transition': [
        'Epithelial To Mesenchymal Transition', 'Mesenchymal Cell Differentiation'
    ],
    'Transmembrane Receptor Tyrosine Kinase Activity':[
        'Transmembrane Receptor Protein Kinase Activity', 
    ],
    "Cytokine Regulation of Leukocyte Chemotaxis": [
        "Neutrophil Chemotaxis", "Granulocyte Chemotaxis", "Macrophage Chemotaxis"
    ],
    "Sphingolipid Metabolism": [
        "Ceramide Biosynthetic Process", "Sphingoid Biosynthetic Process", "Sphingosine Biosynthetic Process"
    ],
    "Protein Glycosylation": ["Protein Glycosylation"],
    "Vascular Morphogenesis": [
        "Embryonic Growth Retardation", "Abnormal Pulmonary Alveolus Morphology", "Failure Of Heart Looping", 
        "Abnormal Vitelline Vascular Remodeling", "Abnormal Anterior Cardinal Vein Morphology"
    ],
    "Other Developmental Abnormalities": [
        "Kyphoscoliosis", "Small Frontal Bone"
    ]
}
"""

thematic_groups_granular = {
    "Angiogenesis & Neovascularization": [
        'Neovascularization Processes Wp4331',
        'Neovascularization Processes',
        'Sprouting Angiogenesis',
        'Vascular Endothelial Growth Factor Receptor Activity',
        'Pathological Neovascularization',
        'Vascular Endothelial Growth Factor Signaling Pathway',
        'Vascular Endothelial Growth Factor Receptor Signaling Pathway',
        'Regulation Of Vascular Endothelial Growth Factor Production',
        'Regulation Of Blood Vessel Remodeling',
        'Abnormal Angiogenesis',
        'Abnormal Vascular Development',
        'Cell Migration Involved In Sprouting Angiogenesis',
        'Increased Angiogenesis',
        'Blood Vessel Endothelial Cell Migration',
        'Failure Of Vascular Branching',
        'Vasculature Development',
        'Positive Regulation Of Vascular Endothelial Growth Factor Production',
        'Vascular Endothelial Cell-Enriched Genes Pmid25700174',
        'Vegf-A Complex',
        'Regulation Of Endothelial Cell Proliferation',
    ],
    
    "Vascular Compartment": [
        'Vasculature',
    ],
    
    "Blood Vessel Tumors & Abnormalities": [
        'Arterial Tortuosity',
        'Abnormal Perineural Vascular Plexus Morphology',
        'Capillary Hemangiomas',
        'Facial Hemangioma',
        'Abnormal Vascular Permeability',
        'Vascular Tortuosity',
        'Aortic Aneurysm',
        'Aortic Dissection',
        'Vascular Ring',
        'Abnormal Capillary Morphology',
        'Internal Hemorrhage',
    ],
    
    "Cardiac Dysfunction & Disease": [
        'Positive Regulation Of Heart Contraction',
        'Mitral Valve Prolapse',
        'Hemopericardium',
        'Thick Pulmonary Valve Cusps',
        'Positive Regulation Of Heart Rate',
        'Increased Heart Ventricle Size',
        'Dilated Heart Ventricle',
        'Small Heart',
        'Abnormal Heart Morphology',
        'Thick Mitral Valve',
        'Perimembraneous Ventricular Septal Defect',
        'Complete Atrioventricular Septal Defect',
        'Ostium Primum Atrial Septal Defect',
        'Thick Aortic Valve Cusps',
        'Bicuspid Aortic Valve',
        'Abnormal Heart Septum Morphology',
        'Thin Myocardium',
        'Abnormal Endocardium Morphology',
        'Pericardial Edema',
    ],
    
    "Cardiac Morphogenesis": [
        'Heart Morphogenesis',
        'Heart Development',
        'Atrial Septum Morphogenesis',
        'Cardiac Atrium Morphogenesis',
        'Cardiocyte Differentiation',
        'Pulmonary Valve Morphogenesis',
        'Abnormal Myocardium Layer Morphology',
        'Failure Of Heart Looping',
        'Ventricular Trabecula Myocardium Morphogenesis',
        'Failure Of Atrioventricular Cushion Closure',
        'Positive Regulation Of Cardiocyte Differentiation',
        'Heart Valve Hyperplasia',
        'Abnormal Heart Ventricle Outflow Tract Morphology',
        'Atrioventricular Valve Development',
        'Atrial Septum Development',
        'Pulmonary Valve Development',
        'Endocardial Cushion Morphogenesis',
        'Outflow Tract Septum Morphogenesis',
        'Cardiac Right Ventricle Morphogenesis',
        'Absent Myocardial Trabeculae',
        'Ventricular Septum Morphogenesis',
        'Ventricular Hypoplasia',
        'Abnormal Truncus Arteriosus Septation',
        'Heart Trabecula Morphogenesis',
        'Double Inlet Heart Left Ventricle',
        'Abnormal Fetal Cardiomyocyte Proliferation',
        'Abnormal Cardiac Outflow Tract Development',
        'Cardiac Ventricle Development',
        'Endocardial Cushion Development',
        'Cardiac Epithelial To Mesenchymal Transition',
    ],
    
    "Neuronal Morphogenesis": [
        'Neuron Differentiation',
        'Generation Of Neurons',
        'Abnormal Neuron Differentiation',
        'Gliogenesis',
        'Dendrite Self-Avoidance',
        'Abnormal Neuron Morphology',
    ],
    
    "Neuronal Structure": [
        'Axon',
        'Neuron Projection',
    ],
    
    "Synaptic Function": [
        'Synaptic Vesicle Endocytosis',
        'Regulation Of Synaptic Vesicle Endocytosis',
        'Presynaptic Modulation Of Chemical Synaptic Transmission',
        'Postsynaptic Density',
        'Inhibitory Synapse',
        'Asymmetric Synapse',
        'Calcium Ion-Regulated Exocytosis Of Neurotransmitter',
        'Regulation Of Calcium Ion-Dependent Exocytosis',
        'Presynaptic Cytosol',
        'Integral Component Of Presynaptic Active Zone Membrane',
        'Integral Component Of Synaptic Vesicle Membrane',
        'Postsynapse',
    ],
    
    "Epithelial To Mesenchymal Transition": [
        'Epithelial To Mesenchymal Transition',
        'Mesenchymal Cell Differentiation',
        'Positive Regulation Of Cardiac Epithelial To Mesenchymal Transition',
        'Regulation Of Epithelial To Mesenchymal Transition Involved In Endocardial Cushion Formation',
    ],
    
    "Transmembrane Receptor Tyrosine Kinase Activity": [
        'Transmembrane Receptor Protein Kinase Activity',
        'Transmembrane Receptor Protein Tyrosine Kinase Activity',
        'Transmembrane Receptor Protein Tyrosine Kinase Signaling Pathway',
        'Protein Tyrosine Kinase Activity',
    ],
    
    "Cytokine Regulation of Leukocyte Chemotaxis": [
        'Neutrophil Chemotaxis',
        'Granulocyte Chemotaxis',
        'Macrophage Chemotaxis',
        'Neutrophil Migration',
        'Macrophage Migration',
        'Regulation Of Leukocyte Chemotaxis',
    ],
    
    "Sphingolipid Metabolism": [
        'Ceramide Biosynthetic Process',
        'Sphingoid Biosynthetic Process',
        'Sphingosine Biosynthetic Process',
        'Sphingosine Metabolic Process',
        'Ganglioside Biosynthetic Process',
        'Ganglioside Metabolic Process',
        'Glycosphingolipid Biosynthetic Process',
        'Sphingolipid Catabolic Process',
        'Ceramide Catabolic Process',
        'Abnormal Sphingomyelin Level',
        'Abnormal Ceramide Level',
        'N-Acylsphingosine Amidohydrolase Activity',
        'Synthesis Of Ceramides And 1 Deoxyceramides',
        'Sphingolipid Pathway',
    ],
    
    "Protein Glycosylation": [
        'Protein Glycosylation',
        'N-Glycan Processing',
        'Protein N-Linked Glycosylation Via Asparagine',
        'Abnormal Protein N-Linked Glycosylation',
        'Abnormal Protein Glycosylation',
        'Abnormal Glycosylation',
        'Alpha-N-Acetylneuraminate Alpha-2,8-Sialyltransferase Activity',
        'Sialyltransferase Activity',
        'Abnormal Isoelectric Focusing Of Serum Transferrin',
        'Glycosylation And Related Congenital Defects',
    ],
    
    "Vascular Morphogenesis": [
        'Embryonic Growth Retardation',
        'Abnormal Pulmonary Alveolus Morphology',
        'Failure Of Heart Looping',
        'Abnormal Vitelline Vascular Remodeling',
        'Abnormal Anterior Cardinal Vein Morphology',
        'Pharyngeal Arch Artery Morphogenesis',
        'Abnormal Aorta Wall Morphology',
        'Persistent Right Dorsal Aorta',
        'Interrupted Aortic Arch, Type B',
        'Interrupted Aortic Arch',
        'Aberrant Origin Of The Right Subclavian Artery',
        'Failure Of Vascular Branching',
        'Vascular Ring',
        'Vasculature Development',
        'Abnormal Dorsal Aorta Morphology',
        'Abnormal Carotid Artery Morphology',
        'Abnormal Pulmonary Artery Morphology',
    ],
    
    "Other Developmental Abnormalities": [
        'Kyphoscoliosis',
        'Small Frontal Bone',
        'Thoracolumbar Scoliosis',
        'Spina Bifida Occulta',
        'Thoracic Kyphosis',
        'Abnormality Of The Thoracic Spine',
        'Abnormal Thoracic Cage Shape',
        'Embryonic Lethality During Organogenesis, Complete Penetrance',
        'Prenatal Lethality, Complete Penetrance',
    ],
    
    "Skeletal Abnormalities": [
        'Abnormal Knee Joint Morphology',
        'Abnormal Trochanter Morphology',
        'Abnormal Osteocyte Morphology',
        'Abnormal Osteoid Morphology',
        'Abnormal Clavicle Morphology',
        'Small Parietal Bone',
        'Small Interparietal Bone',
        'Spondylolisthesis',
        'Abnormal Xiphoid Process Morphology',
        'Coxa Valga',
        'Slender Long Bone',
        'Pes Planus',
        'Proximal Placement Of Thumb',
        'Deviation Of The Thumb',
        'Abnormal Bone Trabecula Morphology',
        'Abnormality Of The Lumbar Spine',
        'Large Fontanelles',
    ],
    
    "Neuromuscular Disorders": [
        'Degeneration Of Anterior Horn Cells',
        'Spinal Muscular Atrophy',
        'Abnormality Of The Anterior Horn Cell',
        'Atrophy/Degeneration Involving Motor Neurons',
        'Abnormality Of The Motor Neurons',
        'Tongue Fasciculations',
        'Muscle Fibrillation',
        'Fasciculations',
        'Difficulty Walking',
        'Frequent Falls',
        'Unsteady Gait',
        'Gowers Sign',
        'Generalized Hypotonia',
        'Paraparesis',
    ],
    
    "Craniofacial Abnormalities": [
        'Downslanted Palpebral Fissures',
        'Absent Maxillary Shelf',
        'Small Mandibular Condyloid Process',
        'Small Frontal Bone',
        'Abnormality Of The Columella',
        'Long Eyelashes',
        'Protruding Tongue',
        'Open Mouth',
    ],
    
    "Immune System Abnormalities": [
        'Decreased T Cell Number',
        'Abnormal Circulating Cytokine Level',
        'Negative Regulation Of Microglial Cell Activation',
        'Regulation Of Macrophage Cytokine Production',
        'Negative Regulation Of Cytokine Production Involved In Immune Response',
        'Negative Regulation Of Macrophage Activation',
        'Regulation Of Complement-Dependent Cytotoxicity',
        'Positive Regulation Of Immune System Process',
        'Increased Circulating Interleukin-12B Level',
        'Cellular Response To Cytokine Stimulus',
        'Neutrophil Degranulation',
    ],
    
    "Respiratory Abnormalities": [
        'Abnormal Gas Homeostasis',
        'Increased Total Lung Capacity',
        'Pulmonary Alveolar Edema',
        'Abnormal Pulmonary Alveolar Sac Morphology',
        'Dilated Respiratory Conducting Tube',
        'Emphysema',
        'Laryngomalacia',
        'Pulmonary Fibrosis',
    ],
    
    "Digestive System Abnormalities": [
        'Decreased Enterocyte Apoptosis',
        'Abnormal Digestion',
        'Rectal Prolapse',
        'Abnormal Small Intestinal Villus Morphology',
        'Gastrointestinal Hemorrhage',
        'Abnormal Liver Morphology',
    ],
    
    "Ocular Abnormalities": [
        'Retina Hyperplasia',
        'Decreased Cornea Stroma Thickness',
        'Opacification Of The Corneal Stroma',
        'Fused Cornea And Lens',
        'Absent Eye Anterior Chamber',
        'Vitreous Body Deposition',
        'Abnormal Cornea Stroma Morphology',
        'Decreased Cornea Thickness',
        'Aplasia/Hypoplasia Of The Lens',
    ],
    
    "Metabolic Abnormalities": [
        'Acidemia',
        'Acidosis',
        'Increased Blood Urea Nitrogen Level',
        'Increased Blood Uric Acid Level',
        'Increased Circulating Lactate Dehydrogenase Level',
        'Abnormal Adipose Tissue Distribution',
        'Response To Ketone',
        'Decreased Circulating Bilirubin Level',
    ],
    
    "Signal Transduction": [
        'Positive Regulation Of Protein Kinase C Signaling',
        'Regulation Of Kinase Activity',
        'Positive Regulation Of Kinase Activity',
        'Protein Phosphorylation',
        'Protein Autophosphorylation',
        'Type Ii Transforming Growth Factor Beta Receptor Binding',
        'Transforming Growth Factor Beta Receptor Binding',
        'Inositol Phosphate-Mediated Signaling',
        'Positive Regulation Of Phosphorylation',
        'Negative Regulation Of Phosphatase Activity',
        'Regulation Of Steroid Biosynthetic Process',
        'Negative Regulation Of Small Gtpase Mediated Signal Transduction',
        'Negative Regulation Of Gtpase Activity',
        'Regulation Of Dopamine Secretion',
        'Positive Regulation Of Mapk Cascade',
        'Positive Regulation Of Stress-Activated Mapk Cascade',
        'Pathway-Restricted Smad Protein Phosphorylation',
        'Hippo Merlin Signaling Dysregulation',
        'Regulation Of Stress-Activated Mapk Cascade',
        'Regulation Of Ras Protein Signal Transduction',
        'Regulation Of Phosphatidylinositol 3-Kinase/Protein Kinase B Signal Transduction',
        'Regulation Of Transforming Growth Factor Beta Production',
        'Negative Regulation Of Ras Protein Signal Transduction',
        'Regulation Of Erk1 And Erk2 Cascade',
    ],
    
    "Lymphatic System Abnormalities": [
        'Lymphedema',
        'Abnormal Lymphangiogenesis',
        'Abnormal Lymph Circulation',
        'Chylous Ascites',
        'Nonimmune Hydrops Fetalis',
        'Abnormal Lymph Node Morphology',
        'Enlarged Lymph Nodes',
    ],
    
    "Neurodegenerative Disorders": [
        'Increased Susceptibility To Neuronal Excitotoxicity',
        'Decreased Dopaminergic Neuron Number',
        'Positive Regulation Of Neuron Apoptotic Process',
        'Hippocampal Neuron Degeneration',
    ],
    
    "Cell Migration": [
        'Positive Regulation Of Cell Migration',
        'Positive Regulation Of Epithelial Cell Migration',
    ],
    
    "Cell Adhesion": [
        'Cell-Cell Adhesion Via Plasma-Membrane Adhesion Molecules',
        'Positive Regulation Of Cell Adhesion Mediated By Integrin',
    ],
    
    "Renal Function Abnormalities": [
        'Increased Urine Protein Level',
        'Hydronephrosis',
        'Hematuria',
        'Abnormal Renal Tubule Epithelium Morphology',
        'Abnormal Kidney Morphology',
        'Glomerulonephritis',
    ],
    
    "Epigenetic Regulation": [
        'Regulation Of Dna Demethylation',
        'Positive Regulation Of Dna Demethylation',
        'Negative Regulation Of Nuclear-Transcribed Mrna Catabolic Process, Nonsense-Mediated Decay',
        'Mrna Modification',
    ],
    
    "Developmental Processes": [
        'Embryo Development Ending In Birth Or Egg Hatching',
        'Pharyngeal System Development',
        'Mesenchyme Morphogenesis',
        'Primary Neural Tube Formation',
        'Limb Morphogenesis',
        'Abnormal Dorsal-Ventral Axis Patterning',
        'Gland Morphogenesis',
    ],
    
    "Reproductive System Abnormalities": [
        'Small Ovary',
        'Testis Hypoplasia',
        'Abnormal Uterine Horn Morphology',
        'Decreased Tertiary Ovarian Follicle Number',
        'Abnormal Mammary Gland Growth During Pregnancy',
    ],
    
    "Behavioral Abnormalities": [
        'Self-Mutilation',
        'Stereotypic Behavior',
        'Intellectual Disability, Progressive',
    ],
    
    "Hematological Abnormalities": [
        'Pale Spleen',
        'Reduced Antithrombin Iii Activity',
        'Increased Partial Thromboplastin Time',
        'Abnormality Of The Intrinsic Pathway',
        'Decreased Splenocyte Number',
        'Increased Hematocrit',
    ],
    
    "Muscular Abnormalities": [
        'Abnormal Muscle Development',
        'Impaired Skeletal Muscle Regeneration',
        'Skeletal Muscle Fiber Atrophy',
        'Dystrophic Muscle',
    ],
    
    "Edema": [
        'Extremity Edema',
        'Nonimmune Hydrops Fetalis',
    ],
    
    "Growth Abnormalities": [
        'Embryonic Growth Retardation',
        'Postnatal Growth Retardation',
    ],
    
    "Dermatological Abnormalities": [
        'Skin Nodule',
        'Thick Dermal Layer',
        'Skin Lesions',
    ],
    
    "Hormonal Regulation": [
        'Response To Progesterone',
        'Decreased Circulating Triiodothyronine Level',
    ],
    
    "Neurological Abnormalities": [
        'Generalized Myoclonic Seizures',
        'Dilated Brain Ventricle',
        'Abnormal Cochlear Ganglion Morphology',
    ],
    
    "Phagocytosis": [
        'Early Phagosome',
        'Negative Regulation Of Phagocytosis',
    ],
    
    "Lysosomal Function": [
        'Regulation Of Lysosomal Protein Catabolic Process',
        'Lytic Vacuole',
    ],
    
    "Cell Death Regulation": [
        'Regulation Of Cell Killing',
        'Positive Regulation Of Neuron Apoptotic Process',
    ],
    
    "Protein Degradation": [
        'Protein K48-Linked Deubiquitination',
    ],
    
    "RNA Processing": [
        'Negative Regulation Of Nuclear-Transcribed Mrna Catabolic Process, Nonsense-Mediated Decay',
        'Mrna Modification',
    ],
    
    "Enzyme Regulation": [
        'Positive Regulation Of Transferase Activity',
        'Positive Regulation Of Oxidoreductase Activity',
    ],
    
    "Cytoskeletal Regulation": [
        'Regulation Of Actin Cytoskeleton',
        'Type Iii Intermediate Filament',
    ],
    
    # Breaking down the overly broad Cellular Compartments category into meaningful subcategories
    "DNA Replication Complexes": [
        'Dna Polymerase Processivity Factor Complex',
        'Pcna Complex',
    ],
    
    "Apoptotic Complexes": [
        'Bax Complex',
    ],
    
    "Innate Immune Cell Granules": [
        'Ficolin-1-Rich Granule Lumen',
        'Ficolin-1-Rich Granule',
    ],
    
    "Secretory and Vesicular Compartments": [
        'Secretory Granule Lumen',
        'Cytoplasmic Vesicle Lumen',
    ],
    
    "Membrane Components": [
        'Spanning Component Of Plasma Membrane',
    ],
    
    "Extracellular Compartments": [
        'Extracellular Region',
        'Extracellular Space',
    ],
    
    "Organelle Structures": [
        'Intracellular Organelle Lumen',
    ],
    
    "Extracellular Matrix Regulation": [
        'Extracellular Matrix Disassembly',
        'Extracellular Matrix Organization',
        'Cellular Component Disassembly',
    ],
    
    "Vascular Regulation & Blood Pressure": [
        'Conversion Of Angiotensinogen To Angiotensin Ii',
    ],
    
    "Intercellular Communication": [
        'Extracellular Vesicle Mediated Signaling In Recipient Cells',
    ],
    
    "Cell Proliferation": [
        'Positive Regulation Of Cell Population Proliferation',
        'Regulation Of Cell Population Proliferation',
    ],
    
    "Developmental Lethality": [
        'Embryonic Lethality During Organogenesis, Complete Penetrance',
        'Premature Death',
        'Prenatal Lethality, Complete Penetrance',
    ],
    
    "Prostaglandin Metabolism": [
        'Prostaglandin Metabolic Process',
    ],
    
    "Wound Healing": [
        'Wound Healing',
    ],
    
    "Positive Regulation of Cellular Processes": [
        'Positive Regulation Of Cellular Process',
    ],
    
    "Other": [
        'Vesicle Organization',
        'Vascular Associated Smooth Muscle Contraction',
        'Circulatory System Development',
        'Positive Regulation Of Blood Circulation',
        'Prostanoid Biosynthetic Process',
        'Catecholamine Biosynthetic Process',
        'Phasic Smooth Muscle Contraction',
        'Prostate Gland Anterior Lobe Hyperplasia',
        'Dopamine Metabolic Process',
        'Enhanced Exercise Endurance',
        'Establishment Of Vesicle Localization',
        'Organelle Membrane Fusion',
        'Plasma Membrane Repair',
        'Establishment Of Endothelial Barrier',
        'Positive Regulation Of Stem Cell Differentiation',
        'Protein Homodimerization Activity',
        'Wnt Receptor Activity',
        'Ephrin Receptor Activity',
        'Blood Vessel Congestion',
        'Abnormal Circulatory System',
        'Regulation Of Tissue Remodeling',
        'Calcium-Ion Regulated Exocytosis',
        'Intracranial Hypertension',
    ],
}


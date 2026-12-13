# VDM critical assessment — figure reproduction

Figure reproduction component. From this directory, install dependencies with `python -m pip install -r requirements.txt`, then run `python scripts/generate_figures.py`. Seven supplied CSV inputs reproduce six PNG and six SVG figures in `11_Results/Final_Figures`. All six PNGs were compared pixel-for-pixel with the original bundle and matched. SVG files were generated but not independently compared. This test does not validate upstream analyses or published source values.

Source: notebook cell 107; changes limited to relative project path, noninteractive Agg backend, removal of interactive display and Colab ZIP download.

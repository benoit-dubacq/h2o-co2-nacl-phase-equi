import "./style.css";
import { runFluid } from "./fluidmin";
import Chart from "chart.js/auto";

const errorBarsPlugin = {
  id: "errorBars",
  afterDatasetsDraw(chart: Chart) {
    const meta = chart.getDatasetMeta(0);
    const pts = meta.data;
    const xScale = chart.scales.x;
    const yScale = chart.scales.y;
    const data = chart.data.datasets[0].data as { x: number; y: number; err: number }[];
    const ctx = chart.ctx;
    ctx.save();
    ctx.strokeStyle = "rgba(0,0,0,0.7)";
    ctx.lineWidth = 1;
    pts.forEach((_, i) => {
      const d = data[i];
      if (!d || !d.err) return;
      const x = xScale.getPixelForValue(d.x);
      const yTop = yScale.getPixelForValue(d.y + d.err);
      const yBot = yScale.getPixelForValue(d.y - d.err);
      ctx.beginPath();
      ctx.moveTo(x, yTop); ctx.lineTo(x, yBot);
      ctx.moveTo(x - 4, yTop); ctx.lineTo(x + 4, yTop);
      ctx.moveTo(x - 4, yBot); ctx.lineTo(x + 4, yBot);
      ctx.stroke();
    });
    ctx.restore();
  },
};

Chart.register(errorBarsPlugin);

const app = document.querySelector<HTMLDivElement>("#app")!;
app.innerHTML = `
<div id='title'>
	<h2 class='title'> H<sub>2</sub>O - CO<sub>2</sub> - NaCl phase calculations </h2>
	<p> Phase properties and an activity model for phase equilibria</p>
</div>
<div class='readable'>
	<table class="container"><tr>
	<td colspan="2">
	<h3>Composition and physical properties of fluids and gases in the H<sub>2</sub>O-CO<sub>2</sub>-NaCl system:</h3>
	</td></tr>
	<tr><td class="half">
	<ul>
		<li> CO<sub>2</sub> solubility in water and brine</li>
		<li> Viscosity of water and carbon dioxide</li>
		<li> Density of water and carbon dioxide</li>
		<li> Water content of gas phase</li>
		<li> H<sub>2</sub>O and CO<sub>2</sub> activity</li>
	</ul>
	</td>
	<td class="half">
	<h1>&#x1F9EA;</h1>
	</td>
	</tr>
	</table>
	
	<p>Fill the form below to run the program.</p>
	<div class='bordered tight'>
	<p> Proceed to   <label><input id="nc" type="number" min="2" max="20" value="10" step="1"> calculations, </label>
	  <label>varying 
    <select id="tc">
      <option value="1">pressure</option>
      <option value="2">temperature</option>
      <option value="3">salinity</option>
    </select>
  </label>
<label>from <input id="vin" type="number" value="30" min = "0.1" max = "3000"> <span id="uvin"></span></label>
<label>to <input id="vout" type="number" value="50" min = "0.1" max = "3000"> <span id="uvout"></span></label>, with
<label id="l1"> temperature <input id="a1" type="number" value="30" min = "10" max = "1000"> <span id="u1"></span></label> and 
<label id="l2"> salinity <input id="a2" type="number" step="0.001" value="0.1" min = "0" max = "25"> <span id="u2"></span></label>.
  </p>
  <p>
  <button id="run">RUN &#x25B6; </button>
  </p>
  <canvas id="chart" width="800" height="400" hidden></canvas>
  <label id="plotlabel" hidden>Plot: <select id="col"></select></label>
  
  <h3 id="tabletitle" hidden></h3>
  <p id="dl" hidden><button>Export to CSV</button> with full list of results, including volumes and viscosities</p>
	  <div id="out"></div>
	</div>
	
	<h3>How this works:</h3> 
	<h4>1. Select which of pressure, temperature or salinity will be allowed to vary</h4>
	<p>
	This program calculates the density and viscosity of water and carbon dioxide, and the composition of their mixture where the two phases are in equilibrium (between 10 and 380<span class='unit'>&deg;C</span>, 0.1 to &sim;400 <span class='unit'>MPa</span> and for NaCl concentrations up to 25 <span class='unit'>mol NaCl/kg H<sub>2</sub>O</span>). It uses published thermodynamic and physical models, formatted for <b>iterative use</b> and error propagation, where uncertainties in the thermodynamic model originate from experimental uncertainties and the misfit of the model to the experimental data.
	</p>
	<table class='fig bordered'>
	<tr>
	<td>
	<img src="Fig_1_web.png" alt="Phase diagram"><br> Adapted from Dubacq et al. (2013).
	</td>
	<td>
	<p class='legend'>
	<b>Simplified phase diagram for CO<sub>2</sub>-H<sub>2</sub>O mixtures.<br></b>
	The solid black curve separates pressure-temperature domains where H<sub>2</sub>O and CO<sub>2</sub> are fully miscible (<q>one-phase domain</q> on the right-hand side) from domains where CO<sub>2</sub>-rich and water-rich phases may coexist. Note that pressure is on a logarithmic scale. <br>T&amp;F 1963: measurements of Todheide and Franck (1963). <br>T&amp;K 1964: measurements of Takenouchi and Kennedy (1964). <br>H&amp;P 2003: model of Holland and Powell (2003), valid above 300<span class='unit'>&deg;C</span> and 300 <span class='unit'>MPa</span> (open circles) but not below (small red circles). <br> The stability fields of high pressure - low temperature solid phases (ices and clathrates) are not represented.
	</p>
	</td>
	</tr>
	</table>
	<p>
	In the figure above, the green field (<q>two-phase domain</q>) indicates pressure-temperature conditions for which the program is supposed to calculate the solubility of CO<sub>2</sub> in water (or NaCl-brine) and that of H<sub>2</sub>O in the CO<sub>2</sub>-rich phase. The program estimates the density and viscosity of H<sub>2</sub>O and CO<sub>2</sub> in both two-phase and one-phase domains (green and pale pink).<br> The thermodynamic model has not been parametrised above &sim;400 <span class='unit'>MPa</span> (i.e., in the white domain) as experimental results in this range are sparse.
	</p>

	<h4>2. Provide additional conditions:</h4>
	<p>
	Indicate the number of points (up to 20) for the calculation, the range of the varying variable (minimum and maximum temperature, pressure or salinity) and constant values for the fixed variables.  Exporting ts CSV provides solubility values plus activity coefficients (<i>&gamma;</i>), interaction parameters (the <i>Ws</i> and <i>&alpha;s</i>  of the DH-ASF formalism of Holland and Powell, 2003; and Evans and Powell, 2006) and NaCl dissociation.</li>
	</ul>
	<p>
	The CO<sub>2</sub> solubility model is limited to the green field of the above figure.</p>
	<table class="container"><tr>
	<td class="half">

	<h4>3. Run the model</h4>
	<p> Press RUN. <br>
Error propagation implies Monte-Carlo simulations and calculations can take a few seconds.
</p>

</td>
<td class="half">
<div class='bordered' id='contact'>
Feel free to <a href="https://www.isterre.fr/annuaire/pages-web-du-personnel/benoit-dubacq/">contact the author</a>, feedback is greatly valued.
</div>
</td>
</tr>
</table>

<hr>

<h2>References, sources and comments</h2>
<div class='borderedbox'>
<p> This model originates from <a href="https://doi.org/10.1016/j.gca.2013.02.008">Dubacq et al. (2013)</a> and may be cited as:</p>
 <p style="font-family:Arial,Helvetica,sans-serif;">
<b> Dubacq, B.; Bickle, M. J.; Evans, K. A. (2013) An activity model for phase equilibria in the H<sub>2</sub>O-CO<sub>2</sub>-NaCl system. <i>Geochimica et Cosmochimica Acta</i> 110, 229 - 252. doi: <a href="https://doi.org/10.1016/j.gca.2013.02.008">10.1016/j.gca.2013.02.008</a>
 <br>If your work uses this software, please cite it also: <a href="https://doi.org/10.5281/zenodo.25059177"><img src="https://zenodo.org/badge/github/1489919217.svg" alt="DOI"></a>
 </b></p>
</div>

<h4>Equations of state used here, models and comments:</h4>
<h5>Activity model:</h5>
<ul>
  <li> the thermodynamic approach for modelling mixing and the activity of components is based on the THERMOCALC formalism<sup>[<a href="https://doi.org/10.1111/j.1525-1314.1998.00140.x" title="Holland and Powell, 1998" target="_blank">1</a>,
  <a href="https://doi.org/10.1007/s00410-003-0464-z" title="Holland and Powell, 2003" target="_blank">2</a>,
  <a href="https://doi.org/10.1016/j.gca.2006.08.032" title="Evans and Powell, 2006" target="_blank">3</a>,
  <a href="https://doi.org/10.1016/j.cageo.2006.09.010" title="Evans and Powell, 2007" target="_blank">4</a>,
  <a href="https://doi.org/10.1111/j.1525-1314.2010.00923.x" title="Holland and Powell, 2011" target="_blank">5</a>]</sup>.<br>
	&nbsp;&nbsp;&nbsp;The system is solved for binodal equilibrium, e.g. in a mixture of two components A and B in two phases &phi;1 and &phi;2, equilibrium implies: <br>
	&nbsp;&nbsp;&nbsp;<i>&mu;<sub>A</sub><sup>&phi;1</sup> = &mu;<sub>A</sub><sup>&phi;2</sup></i> and <i>&mu;<sub>B</sub><sup>&phi;1</sup> = &mu;<sub>B</sub><sup>&phi;2</sup></i> where <i>&mu;<sub>M</sub><sup>&phi;N</sup></i> is the 
	chemical potential of component M in phase N, which in turn yields that the activity of a component must be identical in both phases. Therefore, for the A component:<br>
	&nbsp;&nbsp;&nbsp;<i>R T ln(a<sub>A</sub><sup>&phi;1</sup>) = R T ln(a<sub>A</sub><sup>&phi;2</sup>)</i> &hArr; 
	<i>R T ln(x<sub>A</sub><sup>&phi;1</sup>.&gamma;<sub>A</sub><sup>&phi;1</sup>) = R T ln(x<sub>A</sub><sup>&phi;2</sup>.&gamma;<sub>A</sub><sup>&phi;2</sup>)</i><br>
	&nbsp;&nbsp;&nbsp;with <i>R</i> the gas constant, <i>T</i> temperature, <i>x<sub>A</sub><sup>&phi;1</sup></i> the fraction of A in &phi;1 and <i>&gamma;<sub>A</sub><sup>&phi;1</sup></i> the corresponding activity coefficient. 
	The ASF<sup>[<a href="https://doi.org/10.1007/s00410-003-0464-z" title="Holland and Powell, 2003" target="_blank">2</a>]</sup> formalism gives:<br>
	&nbsp;&nbsp;&nbsp;<i>R T ln(&gamma;<sub>A</sub><sup>&phi;1</sup>) = 2 W<sub>AB</sub> x<sub>B</sub><sup>&phi;1</sup>^2 &alpha;<sub>A</sub> &alpha;<sub>B</sub>^2 / ((&alpha;<sub>A</sub> + &alpha;<sub>B</sub>) (x<sub>A</sub><sup>&phi;1</sup> &alpha;<sub>A</sub> +x<sub>B</sub><sup>&phi;1</sup> &alpha;<sub>B</sub>)^2) </i><br>
	&nbsp;&nbsp;&nbsp;where <i>W<sub>AB</sub></i>, <i>&alpha;<sub>A</sub></i> and <i>&alpha;<sub>B</sub></i> are interaction parameters controlling the shape and amplitude of the solvus -- i.e., controlling the reciprocal solubilities of A and B in &phi;1 and &phi;2.<br>
	&nbsp;&nbsp;&nbsp;The compositions at binodal equilibrium and associated uncertainties are calculated by energy minimisation (minimising the Gibbs energy of mixing as given in appendix A of the article), because there is no general exact solution to the first equation above.<br>
	&nbsp;&nbsp;&nbsp;Uncertainties in activities are estimated with a Monte-Carlo method from the uncertainties in interaction parameters (<i>&sigma;W<sub>AB</sub></i> and <i>&sigma;&alpha;<sub>B</sub></i>) as analytical error propagation is not straightforward when the number of phase components is greater than 2.
  </li>
  <li> the density model of Anderson et al. (1991)<sup>[<a href="https://doi.org/10.1016/0016-7037(91)90022-W" title="Anderson et al., 1991" target="_blank">6</a>]</sup> is used to calculate the chemical potential of dissolved NaCl (here as a mixture component or "end-member")</li>
  <li> the activity model in the original publication is limited to the two-phase domain where unmixing occurs, 
  it is shown why extrapolating to the one-phase domain is wrong. For convenience the present activity model is restricted to a maximum of 25 molal NaCl, and to the two-phase domain in the binary
  H<sub>2</sub>O-CO<sub>2</sub> -- above the boiling curve of water but below the critical mixing curve approximately defined by <i>T(&deg;C) = 195 + 90*P<sub>bar</sub> - 8*P<sub>bar</sub>^2 - 107*ln(P<sub>bar</sub>)</i>.
  At higher temperatures, the activity model of Holland and Powell (2003)<sup>[<a href="https://doi.org/10.1007/s00410-003-0464-z" title="Holland and Powell, 2003" target="_blank">2</a>]</sup> can be used</li>
  <li> it is assumed that the CO<sub>2</sub>-rich phase contains no sodium chloride, which may be wrong close to the solvus when the CO<sub>2</sub>-rich phase also contains abundant H<sub>2</sub>O.</li>  
</ul>

<h5>Phase properties:</h5>
<ul>
  <li> the CO<sub>2</sub> equation of state of Sterner and Pitzer (1994)<sup>[<a href="https://doi.org/10.1007/BF00307271" title="Sterner and Pitzer, 1994" target="_blank">7</a>]</sup> has been chosen for the volume/density of CO<sub>2</sub></li>
  <li> we use the equation of state given in the 2009 revised release of the IAPWS (International Association for the Properties of Water and Steam)<sup>[<a href="http://www.iapws.org/" title="http://www.iapws.org/" target="_blank">8</a>]</sup>
  for the volume/density of water and its 1997 release for the dielectric constant of water</li>
  <li> the program calculates viscosities (accurately for water and CO<sub>2</sub>, less so for mixtures): 
    <ul>
	<li> with the equation of state in the 2008 revised release of the IAPWS for water<sup>[<a href="http://www.iapws.org/" title="http://www.iapws.org/" target="_blank">8</a>]</sup>, in <i>&mu;</i><span class='unit'>Pa.s</span>, not implemented for the small region around the critical point for which they give an enhancement equation
	- this equation is likely off by &sim;5&#37; at T &#177;3 <span class='unit'>K</span> around the critical point of water (374<span class='unit'>&deg;C</span> - 221 <span class='unit'>bars</span>)</li>
	<li> with the equation of state of Fenghour et al. (1998)<sup>[<a href="https://doi.org/10.1063/1.556013" title="Fenghour et al., 1998" target="_blank">9</a>]</sup> for CO<sub>2</sub>, in <i>&mu;</i><span class='unit'>Pa.s</span>, not using their critical enhancement equation so that 
	the results are less accurate (by &sim;2&#37;) within 5 <span class='unit'>K</span> of the critical point of CO<sub>2</sub> (31<span class='unit'>&deg;C</span> - 74 <span class='unit'>bars</span>)</li>
	<li> for aqueous NaCl solutions, the ratio <i>&eta;r = &eta;(solution) / &eta;(water)</i>, where <i>&eta;</i> is the viscosity, is calculated:<ul>
	<li> in H<sub>2</sub>O-NaCl: with the equation of Mao and Duan (2009)<sup>[<a href="https://doi.org/10.1007/s10765-009-0646-7" title="Mao and Duan, 2009" target="_blank">10</a>]</sup> 
	which is valid from 0 to 300<span class='unit'>&deg;C</span>, 1 to 1000 <span class='unit'>bars</span>, and 0 to 6 <span class='unit'>mol NaCl/kg(H<sub>2</sub>O)</span>. This equation does not extrapolate well to higher temperatures</li>
	<li> in H<sub>2</sub>O-CO<sub>2</sub>-NaCl: with the equation of Bando et al. (2004)<sup>[<a href="https://doi.org/10.1021/je049940f" title="Bando et al., 2004" target="_blank">11</a>]</sup>, 
	valid over a range of pressures and temperatures restricted to 30-60<span class='unit'>&deg;C</span> and 10-20 <span class='unit'>MPa</span>, and which does not extrapolate well. The author is unaware of models allowing 
	calculation of the viscosity of CO<sub>2</sub>-rich aqueous NaCl solutions over a larger range of conditions.</li>
	</ul></li>
	</ul>
    Note that 1 <span class='unit'>Pa.s</span> = 10<sup>6</sup> <i>&mu;</i><span class='unit'>Pa.s</span> = 1 <span class='unit'>kg/m/s</span> = 10 <span class='unit'>Poises</span>.</li>
</ul>

<h4>Structure of the program:</h4>
<table class="bordered tight">
<tr><td class="notsotight2"><img src="structure.png" alt="Program structure"></td>
<td class="notsotight">
<p>Viscosity is given for reference / convenience only, the program does not use it to calculate compositions.</p>
<p>The equations of state for the density of phases are solved numerically with the Nelder-Mead algorithm<sup>[<a href="http://www.nr.com/" title="Numerical Recipes" target="_blank">12</a>]</sup> -
 for this reason it is possible that they fluctuate around critical points. The code solves the above-mentioned equations of state for activities and chemical potentials, and calculates binodal equilibrium in mixtures.</p>
<p>Uncertainties on interaction parameters (<i>Ws</i> and <i>&alpha;s</i>) are calculated analytically with the variance-covariance matrices given in Dubacq et al. (2013),
 which have been estimated from experimental uncertainty and from the misfit of the model to the experimental data. 
 Error propagation on compositions is carried out with MonteCarlo simulations. 
 Input values for temperature, pressure and salinities are automatically rounded to a fixed number of digits. Output values are rounded according to the estimated uncertainty.</p>
<p> The original inversion from experimental data for the activity model presented in our paper has been carried out with Mathematica.</p>

</td></tr>
</table>
<p class='ref'>References:</p>
<ol class='ref'>
  <li>Holland, T. J. B., Powell, R. (1998) An internally consistent thermodynamic data set for phases of petrological interest. <i>Journal of Metamorphic Geology</i>
  16, 3, 309-343. doi: <a href="https://doi.org/10.1111/j.1525-1314.1998.00140.x">10.1111/j.1525-1314.1998.00140.x</a>
  <li>Holland, T. J. B., Powell, R. (2003) Activity-composition relations for phases in petrological calculations: an asymmetric multicomponent formulation. 
  <i>Contributions to Mineralogy and Petrology</i> 145, 4, 492-501. doi: <a href="https://doi.org/10.1007/s00410-003-0464-z">10.1007/s00410-003-0464-z</a> </li>
  <li>Evans, K., Powell, R. (2006) A method for activity calculations in saline and mixed solvent solutions at elevated temperature and pressure: A framework for geological phase equilibria
  calculations <i>Geochimica et Cosmochimica Acta</i> 70, 22, pp. 5488-5506. doi:  <a href="https://doi.org/10.1016/j.gca.2006.08.032">10.1016/j.gca.2006.08.032</a></li>
  <li>Evans, K., Powell, R. (2007) DES-code: A metacode to aid calculation of the chemical potential of aqueous solutions at elevated temperatures and pressures <i>Computers and Geosciences</i>
  33, 789-807. doi: <a href="https://doi.org/10.1016/j.cageo.2006.09.010">10.1016/j.cageo.2006.09.010</a></li>
  <li>Holland, T. J. B., Powell, R. (2011) An improved and extended internally consistent thermodynamic dataset for phases of petrological interest, involving a new equation of state for solids.
  <i>Journal of Metamorphic Geology</i> 29, 333-383. doi: <a href="https://doi.org/10.1111/j.1525-1314.2010.00923.x">10.1111/j.1525-1314.2010.00923.x</a></li>
  <li>Anderson, G., Castet, S., Schott, J., Mesmer, R. (1991) The density model for estimation of thermodynamic parameters of reactions at high temperatures and pressures. 
  <i> Geochimica et Cosmochimica Acta</i> 55, 1769 - 1779. doi: <a href="https://doi.org/10.1016/0016-7037(91)90022-W">10.1016/0016-7037(91)90022-W</a></li>
  <li>Sterner, S., Pitzer, K. (1994) An Equation Of State For Carbon-Dioxide Valid From Zero To Extreme Pressures. 
  <i> Contributions to Mineralogy and Petrology</i> 117, 4, 362-374. doi: <a href="https://doi.org/10.1007/BF00307271">10.1007/BF00307271</a></li>
  <li>IAPWS equations of state are available here: <a href="http://www.iapws.org/">http://www.iapws.org/</a></li>
  <li>Fenghour, A., Wakeham, W. A., Vesovic, V. (1998) The Viscosity of Carbon Dioxide.<i> Journal of Physical and Chemical Reference Data, NIST</i> 27, 31-44. 
  doi: <a href="https://doi.org/10.1063/1.556013">10.1063/1.556013</a></li>
  <li>Mao, S., Duan, Z. (2009) The Viscosity of Aqueous Alkali-Chloride Solutions up to 623 K, 1000 bar, and High Ionic Strength. <i>International Journal of Thermophysics</i> 30, 1510-1523.
  doi: <a href="https://doi.org/10.1007/s10765-009-0646-7">10.1007/s10765-009-0646-7</a></li>
  <li>Bando, S., Takemura, F., Nishio, M., Hihara, E., Akai, M. (2004) Viscosity of Aqueous NaCl Solutions with Dissolved CO<sub>2</sub> at 30 to 60&deg;C and 10 to 20 MPa. 
  <i>Journal of Chemical &amp; Engineering Data</i> 49, 1328-1332. doi: <a href="https://doi.org/10.1021/je049940f">10.1021/je049940f</a></li>
  <li>Numerical Recipes: The Art of Scientific Computing Third Edition (2007) Cambridge University Press, 1256 pp. <a href="http://www.nr.com/">ISBN-10: 0521880688</a> </li>
</ol>
</div>

<table id="bottom">
<tr>
<td class="l">
Copyright 2015-2026 Benoît Dubacq, CNRS.<br>
The present program is distributed under the terms of the <a href="http://www.gnu.org/licenses/gpl.txt">GNU General Public License</a>.
</td>

</td>
</tr>
</table>

`;
const plotCols = ["n CO2 mol/kg H2O","X CO2 (mole fraction)","X CO2 in gas phase","H2O activity","CO2 activity"];
const colNames = ["P (MPa)","T (°C)","n NaCl (mol/kg H2O)","n CO2 mol/kg H2O","\u03C3 n CO2 ","X CO2 (mole fraction)","\u03C3 X CO2","X CO2 in gas phase","\u03C3 X CO2 gas phase","H2O activity","\u03C3 a H2O","CO2 activity","\u03C3 a CO2","activity NaCl0","\u03C3  aNaCl0","activity NaCl+/-","\u03C3 a NaCl+/-","volume H2O","volume CO2","viscosity H2O","viscosity CO2","vcorr","u(vcorr)","vratio","u(vratio)","W H2O-CO2", "\u03C3 W H2O-CO2",
"W CO2-NaCl+/-", "\u03C3 W CO2-NaCl+/-",
"W H2O-NaCl0", "\u03C3 W H2O-NaClo",
"W H2O-NaCl+/-", "\u03C3 W H2O-NaCl+/-",
"\u{1D6FC} CO2", "\u03C3 \u{1D6FC} CO2",
"\u{1D6FC} NaCl0", "\u03C3 \u{1D6FC} NaCl0",
"\u{1D6FC} NaCl+/-", "\u03C3 \u{1D6FC} NaCl+/-",];
const colSel = document.querySelector<HTMLSelectElement>("#col")!;
plotCols.forEach((n) => {
  const o = document.createElement("option");
  o.value = String(colNames.indexOf(n));
  o.textContent = n;
  colSel.appendChild(o);
});
const varName: Record<string, string> = { "1": "pressure", "2": "temperature", "3": "salinity" };

const unitOf: Record<string, string> = { "1": "MPa", "2": "°C", "3": "mol/kg H2O" };

const tcSel = document.querySelector<HTMLSelectElement>("#tc")!;

const cfgs: Record<number, {
  vin: [number, number, number];
  vout: [number, number, number];
  a1: [number, number, number];
  a2: [number, number, number];
  lVin: string; uVin: string;
  lA1: string; uA1: string;
  lA2: string; uA2: string;
}> = {
  1: { vin: [1, 600, 30], vout: [1, 600, 50], a1: [10, 1000, 30], a2: [0, 25, 0.1],
       lVin: "from", uVin: "MPa", lA1: "temperature", uA1: "°C", lA2: "salinity", uA2: "mol/kg H2O" },
  2: { vin: [10, 1000, 30], vout: [10, 1000, 50], a1: [0.1, 3000, 100], a2: [0, 25, 0.1],
       lVin: "from", uVin: "°C", lA1: "pressure", uA1: "MPa", lA2: "salinity", uA2: "mol/kg H2O" },
  3: { vin: [0, 25, 0.1], vout: [0, 25, 1], a1: [0.1, 3000, 100], a2: [10, 1000, 30],
       lVin: "from", uVin: "mol/kg H2O", lA1: "pressure", uA1: "MPa", lA2: "temperature", uA2: "°C" },
};

function applyCfg() {
  const c = cfgs[Number(tcSel.value)];
  const set = (id: string, [mn, mx, val]: [number, number, number]) => {
    const el = document.querySelector<HTMLInputElement>(id)!;
    el.min = String(mn);
    el.max = String(mx);
    el.value = String(val);
  };
  set("#vin", c.vin); set("#vout", c.vout); set("#a1", c.a1); set("#a2", c.a2);
  document.querySelector("#uvin")!.textContent = c.uVin;
  document.querySelector("#uvout")!.textContent = c.uVin;
  document.querySelector("#l1")!.firstChild!.textContent = c.lA1 + " ";
  document.querySelector("#u1")!.textContent = c.uA1;
  document.querySelector("#l2")!.firstChild!.textContent = c.lA2 + " ";
  document.querySelector("#u2")!.textContent = c.uA2;
}

tcSel.addEventListener("change", applyCfg);
applyCfg();

let lastRes: number[][] = [];
let lastCi = 0;
let chart: Chart | undefined;

function drawChart() {
  if (!lastRes.length) return;
  const yi = Number(colSel.value);
  const data = lastRes.map((r) => ({ x: r[lastCi], y: r[yi], err: r[yi + 1] ?? 0 }));
  chart?.destroy();
  chart = new Chart(document.querySelector<HTMLCanvasElement>("#chart")!, {
    type: "line",
    data: { datasets: [{ label: colNames[yi], data, pointRadius: 4 }] },
    options: {
      scales: {
        x: { type: "linear", title: { display: true, text: colNames[lastCi] } },
        y: { title: { display: true, text: colNames[yi] } },
      },
    },
  });
}

colSel.addEventListener("change", drawChart);

document.querySelector("#run")!.addEventListener("click", () => {
  try {
    const num = (id: string) => Number(document.querySelector<HTMLInputElement>(id)!.value);
    const clampEl = (id: string) => {
      const el = document.querySelector<HTMLInputElement>(id)!;
      return Math.min(Number(el.max), Math.max(Number(el.min), Number(el.value)));
    };
    const tc = Number(tcSel.value);
    const nc = Math.min(20, Math.max(2, Math.round(num("#nc"))));
    const vin = clampEl("#vin"), vout = clampEl("#vout"), a1 = clampEl("#a1"), a2 = clampEl("#a2");


    const res = runFluid(vin, vout, a1, a2, nc, tc);
    const onePhaseDetected = res.some((r) => Number.isNaN(r[3]));

    if (!res.length) return;

    lastRes = res;
    lastCi = tc - 1;

    document.querySelector<HTMLElement>("#chart")!.hidden = false;
    document.querySelector<HTMLElement>("#plotlabel")!.hidden = false;

    drawChart();

    const shown = 13;
    const out = document.querySelector<HTMLDivElement>("#out")!;
    const tbl = document.createElement("table");
    tbl.id = "results";
    const head = document.createElement("tr");
    colNames.slice(0, shown).forEach((n) => {
      const th = document.createElement("th");
      th.textContent = n;
      head.appendChild(th);
    });
    tbl.appendChild(head);
    res.forEach((r, i) => {
      const tr = document.createElement("tr");
      tr.className = i % 2 ? "b" : "a";
      r.slice(0, shown).forEach((v) => {
        const td = document.createElement("td");
        td.textContent = typeof v === "number" ? v.toPrecision(6) : String(v);
        tr.appendChild(td);
      });
      tbl.appendChild(tr);
    });
    out.replaceChildren(tbl);

    const title = document.querySelector<HTMLHeadingElement>("#tabletitle")!;
    title.hidden = false;
    title.textContent =
      `Carried out ${nc} calculations with varying ${varName[tc]} from ${vin} ${unitOf[tc]} to ${vout} ${unitOf[tc]}.`;

    if (onePhaseDetected) {
    title.textContent += " Points missing above? The one-phase domain has probably been reached, implying complete miscibility of H2O and CO2 in these conditions. See NaN below (Not A Number).";
    }
    const dl = document.querySelector<HTMLParagraphElement>("#dl")!;
    dl.hidden = false;
    dl.onclick = () => {
      const csv = [colNames.join(";")]
        .concat(res.map((r) => r.map((v) => String(v)).join(";")))
        .join("\n");
      const a = document.createElement("a");
      a.href = URL.createObjectURL(new Blob([csv], { type: "text/csv" }));
      a.download = "fluidmin_results.csv";
      a.click();
      URL.revokeObjectURL(a.href);
    };
  } catch (e) {
    console.error(e);
  }
});

# Network-clustering
Clustering based on networks

In ClustNetworksMeanAndPrecisionExample.R, we give an example to demonstrate the proposed approach. This program can be directly run in R. It has two parts: 1) data simulation. The default example data has three clusters including two clusters each with a chain graph and one cluster with a random graph (Figures below). Each graph has 10 nodes. One data set is simulated, but users can adjust the value of "nData" if more data are prefered. 2) cluster inference. Input and output of each function in this process are provided. Final output from this cluster inference process includes: PeBIC, number of clusters (NumClust), proportions of true positives of clustering (TpData), false positives of clustering (FpData), true positives of graph costruction (GTpData), and false positives of graph construction (GFpData). 

<!-- This is a comment. <img src="./Figures/ChainGraphG1.png" width="600">
<img src="./Figures/ChainGraphG2.png" width="600">
<img src="./Figures/RandomGraphG3.png" width="600"> -->
<table>
  <tr>
    <td>
      <img src="Figures/ChainGraphG1.png" width="300">
        <br>
  <em>Figure 1. Chain graph with 9 edges.</em>
    </td>
    <td>
      <img src="Figures/ChainGraphG2.png" width="300">
            <br>
  <em>Figure 2. Chain graph with 7 edges.</em>
    </td>
    <td>
      <img src="Figures/RandomGraphG3.png" width="300">
            <br>
  <em>Figure 1. Random graph with 10 edges.</em>
    </td>
  </tr>
</table>

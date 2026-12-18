# Network-clustering
Clustering based on networks

In ClustNetworksExampleUpdate.R, we give an example to demonstrate the proposed approach. This program can be directly run in R. It has two parts: 1) Part I, data simulation. The default example data has three clusters including two clusters each with a chain graph and one cluster with a random graph (Figures below). Each graph has 10 nodes. One Monte Carlo (MC) replicate is simulated, but users can adjust the value of "nData" if more MC replicates are preferred. 2) Part II, clustering and graph estimation for each cluster. A description of each function's goal and the input and output of each function are given before the definition of each function. 

Final output from this cluster inference process includes: PeBIC, number of clusters (NumClust), proportions of true positives of clustering (TpData), false positives of clustering (FpData), true positives of graph costruction (GTpData), and false positives of graph construction (GFpData). These output are based on the PeBIC. Users can also output the same set of statistics for results based on LOO-CV and WAIC. 

To help understand the structure of the program, the programs to generate MC replicates (Part I) and are for clustering and graph estimation (Part II) are in the Script folder, PartIDataSimulations.R and PartIIClusteringGraphEst, respectively. 

<!-- This is a comment. <img src="./Figures/ChainGraphG1.png" width="600">
<img src="./Figures/ChainGraphG2.png" width="600">
<img src="./Figures/RandomGraphG3.png" width="600"> -->
<table>
  <tr>
    <td>
      <img src="Figures/ChainGraphG1.png" width="260">
        <br>
  <em>Figure 1. Chain graph with 9 edges.</em>
    </td>
    <td>
      <img src="Figures/ChainGraphG2.png" width="260">
            <br>
  <em>Figure 2. Chain graph with 7 edges.</em>
    </td>
    <td>
      <img src="Figures/RandomGraphG3.png" width="260">
            <br>
  <em>Figure 3. Random graph with 10 edges.</em>
    </td>
  </tr>
</table>

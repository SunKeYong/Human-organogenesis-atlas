

mkdir deeptools_Fig2K
cd deeptools_Fig2K

cp ../Bigwig_files/C1.18.bw . &
cp ../Bigwig_files/C2.18.bw . &
cp ../Bigwig_files/C3.1.bw . &
cp ../Bigwig_files/C4.6.bw . &
cp ../Bigwig_files/C5.1.bw . &
cp ../Bigwig_files/C6.2.bw . &
cp ../Bigwig_files/C7.2.bw . &
cp ../Bigwig_files/C8.15.bw . &
cp ../Bigwig_files/C9.6.bw . &
cp ../Bigwig_files/C10.2.bw . &
cp ../Bigwig_files/C11.1.bw . &
#
#
cp ../marker_peaks_individual_p0.0001/C1.18_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C2.18_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C3.1_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C4.6_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C5.1_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C6.2_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C7.2_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C8.15_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C9.6_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C10.2_marker_peaks.txt .
cp ../marker_peaks_individual_p0.0001/C11.1_marker_peaks.txt .


awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C1.18_marker_peaks.txt > C1.18_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C10.2_marker_peaks.txt > C10.2_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C11.1_marker_peaks.txt > C11.1_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C2.18_marker_peaks.txt > C2.18_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C3.1_marker_peaks.txt > C3.1_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C4.6_marker_peaks.txt > C4.6_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C5.1_marker_peaks.txt > C5.1_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C6.2_marker_peaks.txt > C6.2_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C7.2_marker_peaks.txt > C7.2_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C8.15_marker_peaks.txt > C8.15_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C9.6_marker_peaks.txt > C9.6_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C10.2_marker_peaks.txt > C10.2_marker_peaks.bed
awk -F '[:-]' 'BEGIN{OFS="\t"} {print $1, $2, $3}' C11.1_marker_peaks.txt > C11.1_marker_peaks.bed


computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C1.18_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40  -o C1.18.deeptools.gz --outFileSortedRegions C1.18.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C2.18_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40  -o C2.18.deeptools.gz --outFileSortedRegions C2.18.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C3.1_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40   -o C3.1.deeptools.gz --outFileSortedRegions C3.1.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C4.6_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40   -o C4.6.deeptools.gz --outFileSortedRegions C4.6.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C5.1_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40   -o C5.1.deeptools.gz --outFileSortedRegions C5.1.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C6.2_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40   -o C6.2.deeptools.gz --outFileSortedRegions C6.2.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C7.2_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40   -o C7.2.deeptools.gz --outFileSortedRegions C7.2.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C8.15_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40  -o C8.15.deeptools.gz --outFileSortedRegions C8.15.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C9.6_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40   -o C9.6.deeptools.gz --outFileSortedRegions C9.6.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C10.2_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40  -o C10.2.deeptools.gz --outFileSortedRegions C10.2.deeptools.bed
computeMatrix reference-point  --referencePoint center  -p 16 -b 1000 -a 1000 -R  $peak_path/C11.1_marker_peaks.bed -S ./*.bw  --skipZeros --binSize 40  -o C11.1.deeptools.gz --outFileSortedRegions C11.1.deeptools.bed
#
plotHeatmap -m C1.18.deeptools.gz  -out C1.18.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C2.18.deeptools.gz  -out C2.18.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C3.1.deeptools.gz  -out C3.1.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C4.6.deeptools.gz  -out C4.6.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C5.1.deeptools.gz  -out C5.1.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C6.2.deeptools.gz  -out C6.2.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C7.2.deeptools.gz  -out C7.2.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C8.15.deeptools.gz  -out C8.15.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C9.6.deeptools.gz  -out C9.6.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C10.2.deeptools.gz  -out C10.2.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 
plotHeatmap -m C11.1.deeptools.gz  -out C11.1.Heatmap.pdf   --colorList "#f0f0f0",'#F7FBFF','#C6DBEF','#9ECAE1','#6BAED6','#4292C6','#2171B5','#084594'  --dpi 300   --zMin 10 --sortRegions no --missingDataColor white  --whatToShow 'heatmap only' 

















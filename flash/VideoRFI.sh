#!/bin/bash
# 
# 
# to run   ./DataSelect.sh

cd plots

for p in RFI_ant*.pdf  # ${PDFlist}
do 
   echo "converting pdf file - ${p%.*}"
   convert -density 200 ${p%.*}.pdf ${p%.*}.jpg
done

ffmpeg -framerate 2 -pattern_type glob -i '*.jpg' -vf "scale=trunc(iw/10)*2:trunc(ih/10)*2" -c:v libx264 -pix_fmt yuv420p -r 2 RFI_video.mp4

rm RFI_ant*.jpg

exit

# to use with:   convert -density 400 ${p%.*}.pdf ${p%.*}.jpg
ffmpeg -framerate 2 -pattern_type glob -i '*.jpg' -vf "scale=trunc(iw/20)*2:trunc(ih/20)*2" -c:v libx264 -pix_fmt yuv420p -r 2 RFI_series_400.mp4
# gives about the same results as the 200 option with much larger jpg files.
exit

#from png:
ffmpeg -r 1/5 -i img%03d.png -c:v libx264 -r 30 -pix_fmt yuv420p out.mp4
# Useful https://www.michelleenos.com/notes/ffmpeg-gif-video/
# https://www.ffmpeg-micro.com/blog/ffmpeg-create-video-from-images
convert -density 400 n2010.pdf n2010.jpg   # works to convert .pdf to .jpg
ffmpeg -framerate 120 -i frame-%04d.png -vf "scale=1920:1080:force_original_aspect_ratio=decrease,pad=1920:1080:(ow-iw)/2:(oh-ih)/2:color=white" output.mp4
# -framerate 120 # gives 120 frames/sec
# -i frame_%03d.png is the input pattern. %03d matches zero-padded three-digit numbers (001, 002, 003). Use %04d for four digits.
# -c:v libx264 encodes with H.264, the most widely supported video codec.
# -pix_fmt yuv420p forces a pixel format compatible with every browser and player. 
# -r 30 sets the output frame rate to 30fps.
#  -pattern_type glob -i '*.png' to use alphabetically sorted filenames
#Dimensions must be even. H.264 requires both width and height to be divisible by 2. 
#A 641x481 image will fail with height not divisible by 2. Fix it by scaling:
ffmpeg -framerate 1 -i frame_%03d.png -c:v libx264 -pix_fmt yuv420p -vf "scale=trunc(iw/2)*2:trunc(ih/2)*2" -r 30 output.mp4


 The input file size is too large for yuv420p, so you would either need to scale the images before conversion or use ffmpeg to do so. 
 Also, I do not know why, but when I use the pattern matcher %d it seems to only capture 1 image file even though there are 4 that match. 
 The following command produces a video, but with frames out of order:

ffmpeg -framerate 2 -pattern_type glob -i '*.jpg'  -vf "scale=3840:2160:force_original_aspect_ratio=decrease,pad=3840:2160:(ow-iw)/2:(oh-ih)/2" -c:v libx264 -pix_fmt yuv420p output.mp4

Might be worth trying the method where you list all of the jpegs in order in a text file and feed it into ffpeg via:

ffmpeg -f concat -i jpegfilelist.txt output.mp4


ffmpeg -framerate 2 -i RFI_ant-26C-4L161_7%d.jpg -vf "scale=trunc(iw/20)*2:trunc(ih/20)*2" -pix_fmt yuv420p -r 2 output.mp4


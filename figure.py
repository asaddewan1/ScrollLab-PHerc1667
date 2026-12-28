from reader28 import *
from PIL import Image,ImageDraw,ImageFont
def run():
    a=grid()
    with open('samples28.csv') as f:rows=list(csv.DictReader(f))
    c=fit_transfer(get((0,32,13,13)),get((1,32,13,13)))
    page=Image.new('RGB',(950,660),'#101a29')
    draw=ImageDraw.Draw(page)
    def label(x,y,s,n=15):draw.text((x,y),s,font=ImageFont.load_default(size=n),fill='white')
    label(20,15,'PHerc1667   /   w013 samples inside two missing blocks',24)
    label(20,54,'Per column, the 12 x 16 mesh window with the most eligible points. Intensity did not affect selection.')
    for k,(y,x) in enumerate(columns):
        points=[r for r in rows if int(r['chunk_y'])==y and int(r['chunk_x'])==x]
        v=np.zeros(a.shape[:2],bool)
        for r in points:v[int(r['row']),int(r['col'])]=True
        sums=np.lib.stride_tricks.sliding_window_view(v,(16,12)).sum((-2,-1))
        i,j=np.unravel_index(sums.argmax(),sums.shape)
        tile=np.full((16,12,3),[63,77,94],dtype='u1')
        base=tile.copy()
        for r in points:
            u,w=int(r['row'])-i,int(r['col'])-j
            if 0<=u<16 and 0<=w<12:
                tile[u,w]=round(float(r['preview'])) if r['accepted']=='True' else [240,141,61]
                base[u,w]=0
        left=20+232*k
        label(left,92,f'Y {y}   X {x}   /   {len(points)} vertices')
        for l,(name,b) in enumerate([('Missing',base),('Preview',tile)]):
            label(left+l*110,122,name)
            page.paste(Image.fromarray(b).resize((96,128),0),(left+l*110,145))
        raw=get((1,34,y,x))[64]
        xy=Image.fromarray(map8(raw,c)).resize((206,206),0).convert('RGB')
        pen=ImageDraw.Draw(xy)
        for u,w in np.argwhere(v):
            px,py,pz=a[u,w]
            if abs(pz-4416)<=8:
                cx,cy=(px-x*128)*206/128,(py-y*128)*206/128
                pen.ellipse((cx-2,cy-2,cx+2,cy+2),outline='#10ffe3')
        page.paste(xy,(left,321))
        label(left,287,f'Mesh origin {i}, {j}')
        label(left,542,f"{sum(float(r['preview'] or 0)>0 for r in points)} positive across column")
    label(20,589,'XY context at Z 4416 from the original scan. Cyan circles locate eligible vertices within 8 voxels of this slice.')
    label(20,617,'Blue-gray = outside sample. Orange = withheld. The original scan includes background. No readability claim.')
    page.save('surface28.png')
if __name__=='__main__':run()

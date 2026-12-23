// Build in a WASI reactor with the 0p CPU kernel and zerop_feat55.h.
// Full-chain features preserve contacts. Only the selected rows enter traceback.
#include "zerop_feat55.h"
#include "alignment.inc"
namespace {
constexpr int MaxChain=2699, Dim=55;
struct Tables {
    short mat[21][21];
    double bg[21];
    int fs[20];
    Tables() {
        build_stock_submat(double(1.4f),mat,bg);
        for (int a=0;a<20;a++) fs[a]=int(std::strchr(FS_ORDER,B62_ORDER[a])-FS_ORDER);
    }
};
const Tables sub;
std::vector<float> features(const float* ca,int n) {
    zerop_feat55::Workspace ws;
    std::vector<float> f(n*Dim),scales(n);
    std::vector<uint8_t> quant(n*Dim);
    zerop_feat55::featurize_quantize_ca_soa(ca,n,f.data(),quant.data(),scales.data(),ws);
    for (int i=0;i<n;i++) {
        float norm=0;
        for (int j=i*Dim;j<(i+1)*Dim;j++) {
            f[j]=(int(quant[j])-90)*scales[i];
            norm+=f[j]*f[j];
        }
        float inv=1.0f/std::max(1e-8f,std::sqrt(norm));
        for (int j=i*Dim;j<(i+1)*Dim;j++) f[j]*=inv;
    }
    return f;
}
}
// Both input CA arrays are float32 x[], y[], z[] in their own unrotated frames.
// Bounds are zero based and inclusive. Output pairs use both full-chain indices.
extern "C" int align_region(const float* x,const uint8_t* a,int length,int first,int last,
                            const float* y,const uint8_t* b,int m,int16_t* out) {
    if (first<0 || first>last || last>=length || length>MaxChain || m<1 || m>MaxChain) return -1;
    const int n=last-first+1;
    for (int i=0;i<length;i++) if (a[i]>=20) return -2;
    for (int j=0;j<m;j++) if (b[j]>=20) return -2;
    const auto q=features(x,length),t=features(y,m);
    std::vector<int> letters(n);
    for (int i=0;i<n;i++) letters[i]=sub.fs[a[i+first]];
    std::vector<float> bias,score(size_t(n)*m),prev,cur,col;
    comp_bias_int8(letters.data(),n,sub.mat,sub.bg,1.f,bias);
    for (int i=0;i<n;i++) {
        const float* qs=&q[(i+first)*Dim];
        const float* aa=B62[a[i+first]];
        for (int j=0;j<m;j++) {
            score[i*m+j]=(55.f*dotD(qs,&t[j*Dim],Dim)-20.f+1.4f*aa[b[j]])+bias[i];
        }
    }
    std::vector<unsigned char> trace;
    float best=0;
    auto path=gotohAffineSW(score.data(),n,m,21.f,2.1f,prev,cur,col,trace,best);
    int k=0;
    for (auto ij:path) {
        out[k++]=int16_t(ij.first+first);
        out[k++]=int16_t(ij.second);
    }
    return int(path.size());
}

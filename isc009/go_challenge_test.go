package mlkem768
import("testing";"math/rand")
var iscOut ringElement
func BenchmarkISC009(b *testing.B) {
 var aa,bb [256]ringElement; var cb [256]nttElement
 r:=rand.New(rand.NewSource(20261206))
 for i:=range aa {var c [511]int; for j:=range aa[i] {aa[i][j]=fieldElement(r.Intn(q)); x:=r.Intn(7)-3; bb[i][j]=fieldElement((x+q)%q)};cb[i]=ntt(bb[i]);for j:=range aa[i]{for k:=range bb[i]{c[j+k]+=int(aa[i][j])*int(bb[i][k])}};got:=inverseNTT(nttMul(ntt(aa[i]),cb[i])); for j:=range got {v:=c[j];if j+256<511{v-=c[j+256]};v=(v%q+q)%q;if int(got[j])!=v{b.Fatal("oracle mismatch")}} }
 b.Run("full",func(b *testing.B){for i:=0;i<b.N;i++{j:=i%256;iscOut=inverseNTT(nttMul(ntt(aa[j]),ntt(bb[j])))}})
 b.Run("cached",func(b *testing.B){for i:=0;i<b.N;i++{j:=i%256;iscOut=inverseNTT(nttMul(ntt(aa[j]),cb[j]))}})
}

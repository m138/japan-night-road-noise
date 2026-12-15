const {chromium}=require('playwright');
(async()=>{const b=await chromium.launch({args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 const p=await b.newPage({viewport:{width:+process.argv[3]||2000,height:+process.argv[4]||1400}});
 p.on('console',m=>console.log('console',m.text())); p.on('pageerror',e=>console.log('err',e.message));
 await p.goto('http://127.0.0.1:8765/index.html?'+process.argv[2]); await p.waitForFunction('window.DONE===true',{timeout:120000});
 const d=await p.evaluate(()=>document.querySelector('canvas').toDataURL('image/png')); require('fs').writeFileSync(process.argv[5],Buffer.from(d.split(',')[1],'base64')); await b.close();})();

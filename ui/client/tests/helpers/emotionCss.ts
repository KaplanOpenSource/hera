// jsdom reads CSS slowly, so tests empty MUI's style blocks; a test file may have no DOM.
let nativeAppend: typeof Node.prototype.appendChild | undefined;
if (typeof HTMLStyleElement !== 'undefined') {
  nativeAppend = HTMLStyleElement.prototype.appendChild;
}

export const dropEmotionCss = () => {
  if (nativeAppend) {
    HTMLStyleElement.prototype.appendChild = function <T extends Node>(this: HTMLStyleElement, child: T) {
      if (this.hasAttribute('data-emotion')) {
        child.textContent = '';
      }
      return nativeAppend!.call(this, child) as T;
    };
  }
};

// For a test that checks styles. Call it before the first render.
export const keepEmotionCss = () => {
  if (nativeAppend) {
    HTMLStyleElement.prototype.appendChild = nativeAppend;
  }
};

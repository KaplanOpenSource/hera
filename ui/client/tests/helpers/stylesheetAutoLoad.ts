// jsdom never loads stylesheets, so tests fire "load" as soon as a link gets its href.
// A test file may run without a DOM, where there is nothing to patch.
let nativeHref: PropertyDescriptor | undefined;
if (typeof HTMLLinkElement !== 'undefined') {
  nativeHref = Object.getOwnPropertyDescriptor(HTMLLinkElement.prototype, 'href');
}

export const autoLoadStylesheets = () => {
  if (nativeHref) {
    Object.defineProperty(HTMLLinkElement.prototype, 'href', {
      ...nativeHref,
      set(this: HTMLLinkElement, value: string) {
        nativeHref.set!.call(this, value);
        this.dispatchEvent(new Event('load'));
      },
    });
  }
};

// For a test that fires "load" and "error" itself.
export const holdStylesheets = () => {
  if (nativeHref) {
    Object.defineProperty(HTMLLinkElement.prototype, 'href', nativeHref);
  }
};

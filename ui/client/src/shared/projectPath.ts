// URL path of a project, optionally pointing at one of its documents.
export const projectPath = (projectName: string, docOid?: string): string => {
  const base = '/' + encodeURIComponent(projectName);
  if (docOid) {
    return `${base}/${docOid}`;
  }
  return base;
};

// URL path of an applet page; the key is a document id or an applet name.
export const appletPath = (projectName: string, appletKey: string): string => {
  return `/${encodeURIComponent(projectName)}/applet/${encodeURIComponent(appletKey)}`;
};

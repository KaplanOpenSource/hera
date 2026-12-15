// URL path of a project, optionally pointing at one of its documents.
export const projectPath = (projectName: string, docOid?: string): string => {
  const base = '/' + encodeURIComponent(projectName);
  if (docOid) {
    return `${base}/${docOid}`;
  }
  return base;
};

// URL path of a workflow document's applet page.
export const appletPath = (projectName: string, docId: string): string => {
  return `/${encodeURIComponent(projectName)}/applet/${docId}`;
};
